#include <pcl/common/transforms.h>
#include <omp.h>
#include "utils/thread_scheduling.h"
#include "common/imu_body_velocity.h"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "common/debug_event.h"
#include "common/options.h"
#include "common/pcd_io.h"
#include "core/lightning_math.hpp"
#include "laser_mapping.h"
#include "imu_stationarity.h"

#include <opencv2/core/mat.hpp>
#include <opencv2/highgui.hpp>
#include <opencv2/imgproc.hpp>

#include "ui/pangolin_window.h"
#include "utils/compute_budget.h"
#include "utils/compute_profiling.h"
#include "utils/causal_trace.h"
#include "utils/offline_prediction_trace.h"
#include "wrapper/ros_utils.h"

namespace lightning {

// 不跨断流、回拨或过长预滚拼接静止证据。扫描只保留共享引用，成功或拒绝后立即释放。
bool ImuProcess::AppendCandidate(const MeasureGroup &meas) {
    const double end = meas.lidar_end_time_;
    if (!meas.scan_ || meas.scan_->empty() || !std::isfinite(end) ||
        init_scans_.size() >= 100 || init_samples_.size() + meas.imu_.size() > 4000 ||
        (!init_scans_.empty() && (end <= init_last_scan_time_ || end - init_last_scan_time_ > .25))) {
        return false;
    }
    for (const auto &imu : meas.imu_) {
        if (!imu || !std::isfinite(imu->timestamp) || !imu->angular_velocity.allFinite() ||
            !imu->linear_acceleration.allFinite()) return false;
        if (init_samples_.empty() && imu->timestamp < meas.lidar_begin_time_ - .01) continue;
        if (!init_samples_.empty()) {
            const double gap = imu->timestamp - init_samples_.back()->timestamp;
            if (gap <= 0. || gap > .05) return false;
        }
        init_samples_.push_back(imu);
    }
    if (init_samples_.empty() || std::abs(end - init_samples_.back()->timestamp) > .05) return false;
    init_scans_.push_back(meas.scan_);
    init_last_scan_time_ = end;
    return true;
}

bool ImuProcess::StationaryWindow() const {
    // 比较分段均值，防止相反方向的转动和加减速在全窗均值中抵消。
    double gyro_peak = 0., acc_peak = 0.;
    const auto n = init_samples_.size();
    if (n < 4 || mean_acc_.norm() < 1e-6) return false;
    for (std::size_t part = 0; part < 4; ++part) {
        Vec3d gyro = Vec3d::Zero(), acc = Vec3d::Zero();
        const auto first = n * part / 4, last = n * (part + 1) / 4;
        for (auto i = first; i < last; ++i) {
            gyro += init_samples_[i]->angular_velocity;
            acc += init_samples_[i]->linear_acceleration;
        }
        const double count = static_cast<double>(last - first);
        gyro_peak = std::max(gyro_peak, (gyro / count - mean_gyr_).norm());
        acc_peak = std::max(acc_peak, (acc / count - mean_acc_).norm() / mean_acc_.norm());
    }
    const bool stable = gyro_peak <= .003 && acc_peak <= .015;
    const auto e = stable ? startup::CheckStaticSurfaces(init_scans_) : startup::StaticEvidence{};
    LOG(INFO) << "event=IMU_INIT_STATIC_CHECK 启动静止检查 gyro_peak_rad_s=" << gyro_peak
              << " acc_peak_g=" << acc_peak << " imu_stable=" << stable << " planes=" << e.planes
              << " observable=" << e.observable << " offset_m=" << e.offset_m
              << " angle_rad=" << e.angle_rad << " rms_m=" << e.rms_m << " passed=" << e.Passed();
    return e.Passed();
}

/**
 * @brief 配置 LIO 前端并绑定观测与预测回调。
 *
 * @par 主要流程
 * 1. <b>读取并验证运行配置</b>：加载预处理、IMU、地图和滤波选项，失败即返回。
 * 2. <b>创建局部地图</b>：按已读取的体素选项构造 IVox。
 * 3. <b>配置滤波器及激光观测</b>：设置迭代与状态更新策略，绑定 ObsModel 后初始化 ESKF 选项。
 * 4. <b>绑定预测后轮速更新</b>：设置高频状态开关并注册 IMU 预测后的软观测回调。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 4”对应，可按阶段定位源码。
 *
 * @note 本函数只完成配置和回调绑定；IMU 静止初始化及首帧地图在后续数据处理中完成。
 * 回调在这里注册，在 ImuProcess 后续预测时才执行。
 *
 * @param config_yaml LIO 配置文件路径。
 * @return 配置成功返回 true；参数加载失败返回 false。
 * @note 文件读取及部分 YAML 转换可能向外传播异常。
 */
bool LaserMapping::Init(const std::string &config_yaml) {
    // 阶段 1：读取并验证运行配置。
    LOG(INFO) << "event=LIO_INIT 开始初始化激光惯性前端 config=" << config_yaml;
    if (!LoadParamsFromYAML(config_yaml)) {
        return false;
    }

    // 阶段 2：创建局部地图。
    // localmap init (after LoadParams)
    ivox_ = std::make_shared<IVoxType>(ivox_options_);

    // 阶段 3：配置滤波器及激光观测。
    // esekf init
    ESKF::Options eskf_options;
    eskf_options.max_iterations_ = fasterlio::NUM_MAX_ITERATIONS;
    eskf_options.epsi_ = 1e-3 * Eigen::Matrix<double, ESKF::state_dim_, 1>::Ones();
    // 使用Lambda表达式将LaserMapping::ObsModel方法绑定到lidar_obs_func_
    eskf_options.lidar_obs_func_ = [this](NavState &s, ESKF::CustomObservationModel &obs) { ObsModel(s, obs); };
    eskf_options.propagate_velocity_ = propagate_velocity_;
    eskf_options.lidar_update_pose_only_ = lidar_update_pose_only_;
    eskf_options.lidar_update_inertial_states_ = lidar_update_inertial_states_;
    eskf_options.max_update_velocity_step_ = max_update_velocity_step_;
    eskf_options.max_update_gyro_bias_step_ = max_update_gyro_bias_step_;
    eskf_options.max_update_acc_bias_step_ = max_update_acc_bias_step_;
    eskf_options.max_update_gravity_step_ = max_update_gravity_step_;
    eskf_options.use_aa_ = use_aa_;
    kf_.Init(eskf_options);
    // 阶段 4：绑定预测后轮速更新。
    high_frequency_static_hold_ = false;
    velocity_propagation_active_ = propagate_velocity_;
    p_imu_->SetPostPredictCallback([this](ESKF& filter, double timestamp) {
        ApplyWheelSpeedObservation(filter, timestamp,
                                   last_lidar_filter_wheel_timestamp_, false, "lio_predict");
    });

    LOG(INFO) << "event=LIO_ESKF_CONFIG ESKF 激光速度门限 gate=" << max_update_velocity_step_
              << " m/s, adaptive velocity propagation=" << adaptive_velocity_propagation_
              << ", point covariance model=" << (point_noise_enabled_ ? "enabled" : "disabled");
    LOG(INFO) << "event=LIO_WHEEL_OBSERVATION 轮速 DR 软观测 observation="
              << (wheel_speed_dr_config_.enabled ? "enabled" : "disabled")
              << ", base_std=" << wheel_speed_dr_config_.base_std_mps
              << " m/s, max_age=" << wheel_speed_dr_config_.max_age_sec << " sec";

    return true;
}

/**
 * @brief 从 YAML 配置前端的传感器、地图、滤波器及运行策略。
 * @param yaml_file 配置文件路径。
 * @return 显式校验成功返回 true；校验失败或已捕获的转换错误返回 false。
 * @note 文件读取及未被捕获的 YAML 转换异常会向外传播。
 */
bool LaserMapping::LoadParamsFromYAML(const std::string &yaml_file) {
    // get params from yaml
    int lidar_type, ivox_nearby_type;
    double gyr_cov, acc_cov, b_gyr_cov, b_acc_cov;
    double filter_size_scan;

    auto yaml = YAML::LoadFile(yaml_file);
    compute::ComputeBudget compute_budget;
    const unsigned int hardware_threads = std::thread::hardware_concurrency();
    compute_budget.lio_threads = static_cast<int>(
        std::min<unsigned int>(hardware_threads == 0 ? 1 : hardware_threads, 128));
    std::string compute_budget_error;
    if (!compute::LoadComputeBudget(yaml, compute_budget, &compute_budget_error)) {
        LOG(ERROR) << "event=LOC_COMPUTE_CONFIG_INVALID 算力预算配置无效 detail=" << compute_budget_error;
        return false;
    }
    lio_parallel_threads_ = compute_budget.lio_threads;
    preprocess_->ParallelThreads() = lio_parallel_threads_;
    try {
        fasterlio::NUM_MAX_ITERATIONS = yaml["fasterlio"]["max_iteration"].as<int>();
        fasterlio::ESTI_PLANE_THRESHOLD = yaml["fasterlio"]["esti_plane_threshold"].as<float>();

        filter_size_scan = yaml["fasterlio"]["filter_size_scan"].as<float>();
        filter_size_map_min_ = yaml["fasterlio"]["filter_size_map"].as<float>();
        keep_first_imu_estimation_ = yaml["fasterlio"]["keep_first_imu_estimation"].as<bool>();
        gyr_cov = yaml["fasterlio"]["gyr_cov"].as<float>();
        acc_cov = yaml["fasterlio"]["acc_cov"].as<float>();
        b_gyr_cov = yaml["fasterlio"]["b_gyr_cov"].as<float>();
        b_acc_cov = yaml["fasterlio"]["b_acc_cov"].as<float>();
        preprocess_->Blind() = yaml["fasterlio"]["blind"].as<double>();
        preprocess_->TimeScale() = yaml["fasterlio"]["time_scale"].as<double>();
        const auto livox_scale = yaml["fasterlio"]["livox_point_time_scale"];
        preprocess_->LivoxPointTimeScale() = livox_scale ? livox_scale.as<double>() : 1.0;
        if (!std::isfinite(preprocess_->LivoxPointTimeScale()) ||
            preprocess_->LivoxPointTimeScale() <= 0.0) {
            LOG(ERROR) << "event=LIO_CONFIG_INVALID livox_point_time_scale 无效";
            return false;
        }
        lidar_type = yaml["fasterlio"]["lidar_type"].as<int>();
        preprocess_->NumScans() = yaml["fasterlio"]["scan_line"].as<int>();
        preprocess_->PointFilterNum() = yaml["fasterlio"]["point_filter_num"].as<int>();

        extrinT_ = yaml["fasterlio"]["extrinsic_T"].as<std::vector<double>>();
        extrinR_ = yaml["fasterlio"]["extrinsic_R"].as<std::vector<double>>();

        ivox_options_.resolution_ = yaml["fasterlio"]["ivox_grid_resolution"].as<float>();
        ivox_nearby_type = yaml["fasterlio"]["ivox_nearby_type"].as<int>();
        use_aa_ = yaml["fasterlio"]["use_aa"].as<bool>();
        if (yaml["fasterlio"]["propagate_velocity"]) {
            propagate_velocity_ = yaml["fasterlio"]["propagate_velocity"].as<bool>();
        }
        if (yaml["fasterlio"]["lidar_update_pose_only"]) {
            lidar_update_pose_only_ = yaml["fasterlio"]["lidar_update_pose_only"].as<bool>();
        }
        if (yaml["fasterlio"]["lidar_update_inertial_states"]) {
            lidar_update_inertial_states_ = yaml["fasterlio"]["lidar_update_inertial_states"].as<bool>();
        }
        if (yaml["fasterlio"]["max_update_velocity_step"]) {
            max_update_velocity_step_ = yaml["fasterlio"]["max_update_velocity_step"].as<double>();
        }
        if (yaml["fasterlio"]["max_update_gyro_bias_step"]) {
            max_update_gyro_bias_step_ = yaml["fasterlio"]["max_update_gyro_bias_step"].as<double>();
        }
        if (yaml["fasterlio"]["max_update_acc_bias_step"]) {
            max_update_acc_bias_step_ = yaml["fasterlio"]["max_update_acc_bias_step"].as<double>();
        }
        if (yaml["fasterlio"]["max_update_gravity_step"]) {
            max_update_gravity_step_ = yaml["fasterlio"]["max_update_gravity_step"].as<double>();
        }
        if (yaml["fasterlio"]["adaptive_velocity_propagation"]) {
            adaptive_velocity_propagation_ =
                yaml["fasterlio"]["adaptive_velocity_propagation"].as<bool>();
        }
        if (yaml["fasterlio"]["velocity_innovation_ema_alpha"]) {
            velocity_innovation_ema_alpha_ =
                yaml["fasterlio"]["velocity_innovation_ema_alpha"].as<double>();
        }
        if (yaml["fasterlio"]["velocity_innovation_enable_threshold"]) {
            velocity_innovation_enable_threshold_ =
                yaml["fasterlio"]["velocity_innovation_enable_threshold"].as<double>();
        }
        if (yaml["fasterlio"]["velocity_innovation_disable_threshold"]) {
            velocity_innovation_disable_threshold_ =
                yaml["fasterlio"]["velocity_innovation_disable_threshold"].as<double>();
        }
        if (yaml["fasterlio"]["velocity_propagation_max_active_updates"]) {
            velocity_propagation_max_active_updates_ =
                yaml["fasterlio"]["velocity_propagation_max_active_updates"].as<int>();
        }
        if (yaml["fasterlio"]["velocity_propagation_cooldown_updates"]) {
            velocity_propagation_cooldown_updates_ =
                yaml["fasterlio"]["velocity_propagation_cooldown_updates"].as<int>();
        }
        if (velocity_innovation_ema_alpha_ <= 0.0 || velocity_innovation_ema_alpha_ > 1.0 ||
            velocity_innovation_disable_threshold_ < 0.0 ||
            velocity_innovation_enable_threshold_ <= velocity_innovation_disable_threshold_ ||
            velocity_propagation_max_active_updates_ < 0 ||
            velocity_propagation_cooldown_updates_ < 0) {
            LOG(ERROR) << "event=LIO_CONFIG_INVALID 自适应速度递推阈值无效";
            return false;
        }
        skip_lidar_num_ = yaml["fasterlio"]["skip_lidar_num"].as<int>();
        enable_skip_lidar_ = skip_lidar_num_ > 0;

        float height_max = yaml["roi"]["height_max"].as<float>();
        float height_min = yaml["roi"]["height_min"].as<float>();

        preprocess_->SetHeightROI(height_max, height_min);

        options_.kf_dis_th_ = yaml["fasterlio"]["kf_dis_th"].as<double>();
        options_.kf_angle_th_ = yaml["fasterlio"]["kf_angle_th"].as<double>() * M_PI / 180.0;
        options_.enable_icp_part_ = yaml["fasterlio"]["enable_icp_part"].as<bool>();
        options_.min_pts = yaml["fasterlio"]["min_pts"].as<int>();
        options_.plane_icp_weight_ = yaml["fasterlio"]["plane_icp_weight"].as<float>();

        bool use_imu_filter = yaml["fasterlio"]["imu_filter"].as<bool>();
        p_imu_->SetUseIMUFilter(use_imu_filter);
        options_.proj_kfs_ = yaml["fasterlio"]["proj_kfs"].as<bool>();

        const bool sany = yaml["sany_vehicle_config"] ||
                          (yaml["common"] && yaml["common"]["dataset"] &&
                           yaml["common"]["dataset"].as<std::string>() == "sany");
        if (sany && !yaml["imu_initialization"]) {
            LOG(ERROR) << "event=LIO_CONFIG_INVALID 三一配置缺少 imu_initialization 静止初始化参数";
            return false;
        }
        if (yaml["imu_initialization"]) {
            const YAML::Node init = yaml["imu_initialization"];
            ImuProcess::InitializationOptions init_options;
            init_options.require_lidar_stationarity = sany;
            if (init["min_duration"]) init_options.min_duration = init["min_duration"].as<double>();
            if (init["min_samples"]) init_options.min_samples = init["min_samples"].as<int>();
            if (init["max_mean_gyro_norm"]) {
                init_options.max_mean_gyro_norm = init["max_mean_gyro_norm"].as<double>();
            }
            if (init["max_gyro_std"]) init_options.max_gyro_std = init["max_gyro_std"].as<double>();
            if (init["max_acc_std"]) init_options.max_acc_std = init["max_acc_std"].as<double>();
            if (init["min_mean_acc_norm"]) {
                init_options.min_mean_acc_norm = init["min_mean_acc_norm"].as<double>();
            }
            if (init["max_mean_acc_norm"]) {
                init_options.max_mean_acc_norm = init["max_mean_acc_norm"].as<double>();
            }
            if (init["initial_yaw_deg"]) {
                init_options.initial_yaw_deg = init["initial_yaw_deg"].as<double>();
            }
            if (!std::isfinite(init_options.min_duration) || init_options.min_duration <= 0.0 ||
                init_options.min_samples < 2 ||
                init_options.min_mean_acc_norm < 0.0 ||
                init_options.max_mean_acc_norm < init_options.min_mean_acc_norm ||
                !std::isfinite(init_options.initial_yaw_deg)) {
                LOG(ERROR) << "event=LIO_CONFIG_INVALID imu_initialization 配置无效";
                return false;
            }
            p_imu_->SetInitializationOptions(init_options);
        }

        const YAML::Node system = yaml["system"];
        if (yaml["output"] && yaml["output"]["primary_lidar_position_in_body"]) {
            const auto r = yaml["output"]["primary_lidar_position_in_body"].as<std::vector<double>>();
            if (r.size() != 3) return false;
            wheel_speed_dr_config_.rear_to_lidar_body = Vec3d(r[0], r[1], r[2]);
        }
        if (system) {
            if (system["imu_gyro_prefilter_samples"])
                gyro_prefilter_samples_ = system["imu_gyro_prefilter_samples"].as<int>();
            if (system["enable_wheel_speed_dr_observation"]) {
                wheel_speed_dr_config_.enabled =
                    system["enable_wheel_speed_dr_observation"].as<bool>();
            }
            if (system["wheel_speed_dr_base_std_mps"])
                wheel_speed_dr_config_.base_std_mps = system["wheel_speed_dr_base_std_mps"].as<double>();
            if (system["wheel_speed_dr_stationary_std_mps"])
                wheel_speed_dr_config_.stationary_std_mps = system["wheel_speed_dr_stationary_std_mps"].as<double>();
            if (system["wheel_speed_dr_stationary_threshold_mps"])
                wheel_speed_dr_config_.stationary_speed_threshold_mps = system["wheel_speed_dr_stationary_threshold_mps"].as<double>();
            if (system["wheel_speed_dr_use_body_axis"])
                wheel_speed_dr_config_.use_body_axis = system["wheel_speed_dr_use_body_axis"].as<bool>();
            if (system["wheel_speed_dr_lever_arm_enabled"])
                wheel_speed_dr_config_.lever_arm_enabled = system["wheel_speed_dr_lever_arm_enabled"].as<bool>();
            if (system["wheel_speed_dr_lever_gyro_std_radps"])
                wheel_speed_dr_config_.lever_gyro_std_radps = system["wheel_speed_dr_lever_gyro_std_radps"].as<double>();
            if (system["wheel_speed_dr_max_age_sec"])
                wheel_speed_dr_config_.max_age_sec = system["wheel_speed_dr_max_age_sec"].as<double>();
            if (system["wheel_speed_dr_future_tolerance_sec"])
                wheel_speed_dr_config_.future_tolerance_sec = system["wheel_speed_dr_future_tolerance_sec"].as<double>();
            if (system["wheel_speed_dr_max_acceleration_mps2"])
                wheel_speed_dr_config_.max_acceleration_mps2 = system["wheel_speed_dr_max_acceleration_mps2"].as<double>();
            if (system["wheel_speed_dr_max_abs_innovation_mps"])
                wheel_speed_dr_config_.max_abs_innovation_mps = system["wheel_speed_dr_max_abs_innovation_mps"].as<double>();
            if (system["wheel_speed_dr_nis_gate"])
                wheel_speed_dr_config_.normalized_innovation_squared_gate = system["wheel_speed_dr_nis_gate"].as<double>();
            if (system["wheel_speed_dr_torque_reference_nm"])
                wheel_speed_dr_config_.torque_reference_nm = system["wheel_speed_dr_torque_reference_nm"].as<double>();
            if (system["wheel_speed_dr_torque_std_scale"])
                wheel_speed_dr_config_.torque_std_scale = system["wheel_speed_dr_torque_std_scale"].as<double>();
            if (system["wheel_speed_dr_max_velocity_step_mps"])
                wheel_speed_dr_config_.max_velocity_step_mps = system["wheel_speed_dr_max_velocity_step_mps"].as<double>();
        }
        if ((gyro_prefilter_samples_ != 1 && gyro_prefilter_samples_ != 3) ||
            (gyro_prefilter_samples_ > 1 && use_imu_filter) ||
            !wheel_speed_dr_config_.rear_to_lidar_body.allFinite() ||
            !std::isfinite(wheel_speed_dr_config_.lever_gyro_std_radps) ||
            wheel_speed_dr_config_.lever_gyro_std_radps < 0.0 ||
            (wheel_speed_dr_config_.lever_arm_enabled && !wheel_speed_dr_config_.use_body_axis) ||
            wheel_speed_dr_config_.base_std_mps <= 0.0 ||
            wheel_speed_dr_config_.stationary_std_mps <= 0.0 ||
            wheel_speed_dr_config_.stationary_speed_threshold_mps < 0.0 ||
            wheel_speed_dr_config_.max_age_sec <= 0.0 ||
            wheel_speed_dr_config_.future_tolerance_sec < 0.0 ||
            wheel_speed_dr_config_.max_acceleration_mps2 <= 0.0 ||
            wheel_speed_dr_config_.max_abs_innovation_mps <= 0.0 ||
            wheel_speed_dr_config_.normalized_innovation_squared_gate <= 0.0 ||
            wheel_speed_dr_config_.torque_reference_nm <= 0.0 ||
            wheel_speed_dr_config_.torque_std_scale < 0.0 ||
            wheel_speed_dr_config_.max_velocity_step_mps <= 0.0) {
            LOG(ERROR) << "event=LIO_CONFIG_INVALID 轮速 DR 观测配置无效";
            return false;
        }

    } catch (...) {
        LOG(ERROR) << "event=LIO_CONFIG_INVALID 配置值类型转换失败";
        return false;
    }

    LOG(INFO) << "event=LIDAR_TYPE 雷达类型 lidar_type=" << lidar_type;
    if (lidar_type == 1) {
        preprocess_->SetLidarType(LidarType::AVIA);
        LOG(INFO) << "event=LIDAR_TYPE 使用 AVIA 雷达，点时间戳比例 scale="
                  << preprocess_->LivoxPointTimeScale();
    } else if (lidar_type == 2) {
        preprocess_->SetLidarType(LidarType::VELO32);
        LOG(INFO) << "event=LIDAR_TYPE 使用 Velodyne 32 线雷达";
    } else if (lidar_type == 3) {
        preprocess_->SetLidarType(LidarType::OUST64);
        LOG(INFO) << "event=LIDAR_TYPE 使用 OUST 64 线雷达";
    } else if (lidar_type == 4) {
        preprocess_->SetLidarType(LidarType::ROBOSENSE);
        LOG(INFO) << "event=LIDAR_TYPE 使用 RoboSense 雷达";
    } else {
        LOG(WARNING) << "event=LIDAR_TYPE_UNKNOWN 未知的 lidar_type";
        return false;
    }

    if (ivox_nearby_type == 0) {
        ivox_options_.nearby_type_ = IVoxType::NearbyType::CENTER;
    } else if (ivox_nearby_type == 6) {
        ivox_options_.nearby_type_ = IVoxType::NearbyType::NEARBY6;
    } else if (ivox_nearby_type == 18) {
        ivox_options_.nearby_type_ = IVoxType::NearbyType::NEARBY18;
    } else if (ivox_nearby_type == 26) {
        ivox_options_.nearby_type_ = IVoxType::NearbyType::NEARBY26;
    } else {
        LOG(WARNING) << "event=LIO_NEIGHBORHOOD_FALLBACK 未知的 ivox_nearby_type，使用 NEARBY18";
        ivox_options_.nearby_type_ = IVoxType::NearbyType::NEARBY18;
    }

    filter_size_scan_ = filter_size_scan;
    voxel_scan_.setLeafSize(filter_size_scan_, filter_size_scan_, filter_size_scan_);

    offset_t_lidar_fixed_ = math::VecFromArray<double>(extrinT_);
    offset_R_lidar_fixed_ = math::MatFromArray<double>(extrinR_);

    p_imu_->SetExtrinsic(offset_t_lidar_fixed_, offset_R_lidar_fixed_);
    p_imu_->SetGyrCov(Vec3d(gyr_cov, gyr_cov, gyr_cov));
    p_imu_->SetAccCov(Vec3d(acc_cov, acc_cov, acc_cov));
    p_imu_->SetGyrBiasCov(Vec3d(b_gyr_cov, b_gyr_cov, b_gyr_cov));
    p_imu_->SetAccBiasCov(Vec3d(b_acc_cov, b_acc_cov, b_acc_cov));

    std::string multi_lidar_error;
    if (!LoadMultiLidarConfig(yaml, multi_lidar_config_, &multi_lidar_error)) {
        LOG(ERROR) << "event=LIO_CONFIG_INVALID 多雷达配置无效 detail=" << multi_lidar_error;
        return false;
    }
    if (multi_lidar_config_.enabled) {
        multi_lidar_assembler_.Reset(multi_lidar_config_);
        LOG(INFO) << "event=LIO_MULTI_LIDAR 已启用多雷达前端，雷达数量=" << multi_lidar_config_.lidars.size()
                  << ", primary id=" << multi_lidar_config_.primary_lidar_id
                  << ", reorder_window=" << multi_lidar_config_.reorder_window;
        const auto& load = multi_lidar_config_.adaptive_load;
        LOG(INFO) << "event=LIO_POINT_BUDGET_CONFIG 前端点数预算配置 adaptive_enabled=" << load.enabled
                  << " tracking_lidar_count=" << load.tracking_lidar_count
                  << " normal_max_points=" << (load.lio_point_budgets.empty() ? 0 : load.lio_point_budgets.front())
                  << " recovery_max_points=" << load.recovery_lio_point_budget
                  << " recovery_all_sources=1 query_points_capped=0";
    }
    adaptive_lidar_load_controller_.Reset(multi_lidar_config_);
    if (multi_lidar_config_.adaptive_load.enabled && enable_skip_lidar_) {
        LOG(WARNING) << "event=LIO_FIXED_SKIP_IGNORED 已忽略 fasterlio.skip_lidar_num=" << skip_lidar_num_
                     << "；已启用多雷达自适应负载控制，固定跳帧"
                        "会在点数和雷达降载之前延长航位推算时间";
        enable_skip_lidar_ = false;
        skip_lidar_cnt_ = 0;
    }

    std::string self_filter_error;
    if (!LoadSelfPointFilterConfig(yaml, self_point_filter_config_, &self_filter_error)) {
        LOG(ERROR) << "event=LIO_CONFIG_INVALID 车身点过滤配置无效 detail=" << self_filter_error;
        return false;
    }
    if (self_point_filter_config_.enabled) {
        LOG(INFO) << "event=LIO_SELF_FILTER 已启用车体系车身点过滤框 min="
                  << self_point_filter_config_.min_body.transpose() << ", max="
                  << self_point_filter_config_.max_body.transpose();
    }

    const YAML::Node map_export = yaml["map_export"];
    std::string map_export_filter_error;
    if (map_export && !LoadSelfPointFilterConfig(
                          map_export, map_export_self_point_filter_config_,
                          &map_export_filter_error)) {
        LOG(ERROR) << "event=LIO_CONFIG_INVALID 地图导出车身点过滤配置无效 detail="
                   << map_export_filter_error;
        return false;
    }
    if (map_export_self_point_filter_config_.enabled) {
        LOG(INFO) << "event=LIO_MAP_SELF_FILTER 已启用地图导出车身点过滤框 min="
                  << map_export_self_point_filter_config_.min_body.transpose()
                  << ", max="
                  << map_export_self_point_filter_config_.max_body.transpose();
    }

    const YAML::Node noise = yaml["lidar_noise_model"];
    if (noise) {
        point_noise_enabled_ = noise["enabled"] ? noise["enabled"].as<bool>() : false;
        if (noise["range_sigma"]) range_noise_sigma_ = noise["range_sigma"].as<double>();
        if (noise["angular_sigma_deg"]) {
            angular_noise_sigma_rad_ = noise["angular_sigma_deg"].as<double>() * M_PI / 180.0;
        }
        if (noise["reference_sigma"]) noise_reference_sigma_ = noise["reference_sigma"].as<double>();
        if (noise["min_information_scale"]) {
            min_information_scale_ = noise["min_information_scale"].as<double>();
        }
        if (noise["max_information_scale"]) {
            max_information_scale_ = noise["max_information_scale"].as<double>();
        }
        if (point_noise_enabled_ &&
            (range_noise_sigma_ <= 0.0 || angular_noise_sigma_rad_ <= 0.0 || noise_reference_sigma_ <= 0.0 ||
             min_information_scale_ <= 0.0 || max_information_scale_ < min_information_scale_)) {
            LOG(ERROR) << "event=LIO_CONFIG_INVALID lidar_noise_model 参数无效";
            return false;
        }
    }
    LOG(INFO) << "event=LIO_COMPUTE_CONFIG LIO 算力预算 parallel_threads=" << lio_parallel_threads_;
    return true;
}

LaserMapping::LaserMapping(Options options) : options_(options) {
    preprocess_.reset(new PointCloudPreprocess());
    p_imu_.reset(new ImuProcess());
}

void LaserMapping::ProcessWheelSpeed(double timestamp, double longitudinal_speed_mps,
                                     double motor_torque_nm) {
    std::lock_guard<std::mutex> lock(wheel_speed_mutex_);
    ++wheel_speed_dr_stats_.input_count;
    wheel_speed_dr_stats_.last_measurement_mps = longitudinal_speed_mps;
    if (!wheel_speed_dr_config_.enabled) return;
    if (!std::isfinite(timestamp) || timestamp <= 0.0 ||
        !std::isfinite(longitudinal_speed_mps) || !std::isfinite(motor_torque_nm)) {
        ++wheel_speed_dr_stats_.invalid_input_count;
        return;
    }
    if (timestamp <= last_raw_wheel_speed_timestamp_) {
        ++wheel_speed_dr_stats_.timestamp_reject_count;
        return;
    }

    bool acceleration_valid = true;
    if (last_raw_wheel_speed_timestamp_ > std::numeric_limits<double>::lowest()) {
        const double dt = timestamp - last_raw_wheel_speed_timestamp_;
        if (dt > 1e-3) {
            const double acceleration =
                std::abs(longitudinal_speed_mps - last_raw_wheel_speed_mps_) / dt;
            acceleration_valid =
                acceleration <= wheel_speed_dr_config_.max_acceleration_mps2;
        }
    }
    last_raw_wheel_speed_timestamp_ = timestamp;
    last_raw_wheel_speed_mps_ = longitudinal_speed_mps;
    if (!acceleration_valid) {
        ++wheel_speed_dr_stats_.acceleration_reject_count;
        return;
    }

    wheel_speed_buffer_.push_back({timestamp, longitudinal_speed_mps, motor_torque_nm});
    constexpr double kBufferRetentionSec = 2.0;
    while (!wheel_speed_buffer_.empty() &&
           timestamp - wheel_speed_buffer_.front().timestamp > kBufferRetentionSec) {
        wheel_speed_buffer_.pop_front();
    }
}

WheelSpeedDrStats LaserMapping::GetWheelSpeedDrStats() const {
    std::lock_guard<std::mutex> lock(wheel_speed_mutex_);
    return wheel_speed_dr_stats_;
}

double LaserMapping::GetRearAxleSpeedOffset(const NavState& state) const {
    if (!wheel_speed_dr_config_.lever_arm_enabled ||
        std::abs(state.prediction_gyro_timestamp_ - state.timestamp_) > 1e-6) return 0.0;
    const SO3 imu_to_body = GetImuToBodyRotation();
    const Vec3d rear_to_imu = wheel_speed_dr_config_.rear_to_lidar_body - imu_to_body * offset_t_lidar_fixed_;
    return RearAxleSpeedOffset(imu_to_body, state.prediction_gyro_ - state.bg_, rear_to_imu);
}

bool LaserMapping::ApplyWheelSpeedObservation(
    ESKF& filter, double state_timestamp,
    double& last_applied_observation_timestamp, bool high_frequency_filter,
    const char* trace_source) {
    WheelSpeedSample observation;
    WheelSpeedDrConfig config;
    bool found = false;
    {
        std::lock_guard<std::mutex> lock(wheel_speed_mutex_);
        if (!wheel_speed_dr_config_.enabled || !std::isfinite(state_timestamp)) return false;
        config = wheel_speed_dr_config_;
        for (const auto& sample : wheel_speed_buffer_) {
            if (sample.timestamp <= last_applied_observation_timestamp + 1e-9) continue;
            if (sample.timestamp > state_timestamp + config.future_tolerance_sec) break;
            observation = sample;
            found = true;
        }
        if (!found) return false;
        last_applied_observation_timestamp = observation.timestamp;
        if (state_timestamp - observation.timestamp > config.max_age_sec) {
            if (high_frequency_filter) {
                ++wheel_speed_dr_stats_.imu_filter_stale_count;
            } else {
                ++wheel_speed_dr_stats_.lidar_filter_stale_count;
            }
            if (profiling::CausalTraceEnabled()) {
                profiling::CausalEvent event;
                event.kind = "can_update"; event.source = trace_source;
                event.reason = "stale"; event.accepted = 0;
                event.stamp = state_timestamp; event.input_stamp = observation.timestamp;
                event.measured_v = observation.speed_mps;
                profiling::RecordCausalEvent(event);
            }
            return false;
        }
    }

    // A held high-frequency state represents a zero-motion hypothesis. Consume
    // CAN timestamps above but do not alternate a CAN correction with zeroing.
    if (config.lever_arm_enabled && high_frequency_filter && high_frequency_static_hold_) return false;
    if (config.lever_arm_enabled &&
        std::abs(filter.GetX().prediction_gyro_timestamp_ - state_timestamp) > 1e-6) return false;
    const double speed_offset = GetRearAxleSpeedOffset(filter.GetX());
    const Vec3d rear_to_imu = config.rear_to_lidar_body - GetImuToBodyRotation() * offset_t_lidar_fixed_;
    const double lever_variance = config.lever_arm_enabled
        ? std::pow(config.lever_gyro_std_radps, 2) *
          (rear_to_imu.y() * rear_to_imu.y() + rear_to_imu.z() * rear_to_imu.z()) : 0.0;
    const double base_std =
        std::abs(observation.speed_mps) <= config.stationary_speed_threshold_mps
            ? config.stationary_std_mps
            : config.base_std_mps;
    const double torque_ratio =
        std::min(1.0, std::abs(observation.torque_nm) / config.torque_reference_nm);
    const double standard_deviation = std::sqrt(
        std::pow(base_std * (1.0 + config.torque_std_scale * torque_ratio), 2) + lever_variance);
    const SO3 observation_imu_to_body = config.use_body_axis ? GetImuToBodyRotation() : SO3();
    const auto result = filter.UpdateBodyForwardSpeed(
        observation.speed_mps, standard_deviation * standard_deviation,
        config.max_abs_innovation_mps,
        config.normalized_innovation_squared_gate,
        config.max_velocity_step_mps, BodyForwardAxisInImu(observation_imu_to_body), speed_offset);

    if (profiling::CausalTraceEnabled()) {
        const auto& state = filter.GetX();
        profiling::CausalEvent event;
        event.kind = "can_update"; event.source = trace_source; event.reason = result.reason;
        event.stamp = state_timestamp; event.input_stamp = observation.timestamp;
        event.before_v = result.predicted_speed_mps;
        event.after_v = ImuVelocityToBody(observation_imu_to_body,
                                         state.rot_.inverse() * state.vel_).x() - speed_offset;
        event.measured_v = observation.speed_mps; event.innovation = result.innovation_mps;
        event.nis = result.normalized_innovation_squared; event.stddev = standard_deviation;
        event.torque = observation.torque_nm; event.accepted = result.accepted;
        event.hold = high_frequency_filter ? static_cast<int>(high_frequency_static_hold_) : -1;
        profiling::RecordCausalEvent(event);
    }

    {
        std::lock_guard<std::mutex> lock(wheel_speed_mutex_);
        wheel_speed_dr_stats_.last_measurement_mps = observation.speed_mps;
        wheel_speed_dr_stats_.last_predicted_mps = result.predicted_speed_mps;
        wheel_speed_dr_stats_.last_innovation_mps = result.innovation_mps;
        wheel_speed_dr_stats_.last_standard_deviation_mps = standard_deviation;
        wheel_speed_dr_stats_.last_normalized_innovation_squared =
            result.normalized_innovation_squared;
        if (high_frequency_filter) {
            if (result.accepted) ++wheel_speed_dr_stats_.imu_filter_accepted_count;
            else ++wheel_speed_dr_stats_.imu_filter_rejected_count;
        } else {
            if (result.accepted) ++wheel_speed_dr_stats_.lidar_filter_accepted_count;
            else ++wheel_speed_dr_stats_.lidar_filter_rejected_count;
        }
    }
    return result.accepted;
}

void LaserMapping::ResetWheelSpeedIntegrationBridge(double timestamp) {
    std::lock_guard<std::mutex> lock(wheel_speed_mutex_);
    last_lidar_filter_wheel_timestamp_ = timestamp;
    last_imu_filter_wheel_timestamp_ = timestamp;
}

/**
 * @brief 接收单条 IMU，同时维护实时预测和后续激光处理的输入。
 *
 * @par 主要流程
 * 1. <b>检查输入及时间顺序</b>：拒绝无效量测、重复时间戳和时间倒退。
 * 2. <b>执行入口陀螺预滤波</b>：启用时复制样本并平滑角速度，保留调用者的原始量测。
 * 3. <b>推进已初始化的高频状态</b>：从 kf_imu_ 当前时刻预测，并在成功推进后应用轮速与静止约束。
 * 4. <b>记录样本并入队</b>：保存连续积分端点，将同一预处理样本交给后续同步。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 4”对应，可按阶段定位源码。
 *
 * @note 高频预测只在 IMU 初始化后执行；初始化前的合格样本仍然入队。
 * PredictTo() 只积分滤波状态尚未覆盖的正时间间隔，输入检查后持有的缓存锁覆盖后续处理。
 *
 * @param raw_imu 原始 IMU 样本，传感器时间戳单位为秒。
 * @note 样本可能被缓存共享；调用者在提交后应保持其内容不变。
 */
void LaserMapping::ProcessIMU(const lightning::IMUPtr &raw_imu) {
    // 阶段 1：检查输入及时间顺序。
    auto imu = raw_imu;
    if (!imu || !std::isfinite(imu->timestamp) || imu->timestamp <= 0.0 ||
        !imu->angular_velocity.allFinite() || !imu->linear_acceleration.allFinite()) return;
    publish_count_++;

    double timestamp = imu->timestamp;

    UL lock(mtx_buffer_);
    if (timestamp <= last_timestamp_imu_) {
        if (timestamp < last_timestamp_imu_) LOG(WARNING) << "event=IMU_TIMESTAMP_ROLLBACK 拒绝时间戳回退的 IMU 数据";
        return;
    }

    // 阶段 2：执行入口陀螺预滤波。
    // Causal ingress filter shared by LIO, live prediction and replay. Do not
    // mutate the caller's raw sample or filter an overlapping scan twice.
    // Three samples at 200 Hz add about 5 ms signal delay; default is bypass.
    if (gyro_prefilter_samples_ > 1) {
        raw_gyro_window_.push_back(imu->angular_velocity);
        while (raw_gyro_window_.size() > static_cast<std::size_t>(gyro_prefilter_samples_))
            raw_gyro_window_.pop_front();
        imu = std::make_shared<IMU>(*imu);
        imu->angular_velocity.setZero();
        for (const auto& gyro : raw_gyro_window_) imu->angular_velocity += gyro;
        imu->angular_velocity /= static_cast<double>(raw_gyro_window_.size());
    }

    // 阶段 3：推进已初始化的高频状态。
    if (p_imu_->IsIMUInited()) {
        // 更新最新imu状态
        Vec3d raw_acc = imu->linear_acceleration;
        Vec3d gyro = imu->angular_velocity;
        if (high_frequency_previous_imu_ && high_frequency_previous_imu_->timestamp < timestamp &&
            high_frequency_previous_imu_->timestamp <= kf_imu_.GetX().timestamp_) {
            raw_acc = 0.5 * (high_frequency_previous_imu_->linear_acceleration + raw_acc);
            gyro = 0.5 * (high_frequency_previous_imu_->angular_velocity + gyro);
        }
        const Vec3d acc = p_imu_->ScaleAccelerationForPrediction(raw_acc);
        auto& offline_trace = profiling::OfflinePredictionTrace::Instance();
        const auto before = offline_trace.Enabled() ? kf_imu_.GetX() : NavState{};
        if (kf_imu_.PredictTo(timestamp, p_imu_->Q_, gyro, acc)) {
            const auto predicted = offline_trace.Enabled() ? kf_imu_.GetX() : NavState{};
            ApplyWheelSpeedObservation(kf_imu_, timestamp,
                                       last_imu_filter_wheel_timestamp_, true, "imu_predict");
            ApplyHighFrequencyStaticHold();
            if (offline_trace.Enabled()) offline_trace.Record("imu_predict", before, predicted,
                kf_imu_.GetX(), imu->linear_acceleration, acc, gyro,
                kf_imu_.PropagateVelocity(), high_frequency_static_hold_);
        }

        // LOG(INFO) << "newest wrt lidar: " << timestamp - kf_.GetX().timestamp_;

        // 更新ui
        if (ui_) {
            ui_->UpdateNavState(kf_imu_.GetX());
        }
    }

    // 阶段 4：记录样本并入队。
    last_timestamp_imu_ = timestamp;
    high_frequency_previous_imu_ = imu;

    imu_buffer_.emplace_back(imu);
}

/**
 * @brief RunDetailed() 的布尔接口；仅将 kOutput 映射为 true。
 * @note true 不代表激光观测一定被接受；首帧建图也返回 kOutput。
 */
bool LaserMapping::Run() { return RunDetailed() == RunStatus::kOutput; }

/**
 * @brief 执行一帧 LIO，并区分未同步、已消费和有输出。
 *
 * @par 主要流程
 * 1. <b>同步输入并检查连续性</b>：取得一帧数据，处理缺失 IMU、长时间断流并准备帧内统计。
 * 2. <b>完成IMU处理并筛选可用点云</b>：推进初始化或去畸变，再执行自车过滤、过期检查和多雷达观测选择。
 * 3. <b>处理首帧建图与固定跳帧</b>：首帧直接建立地图；配置跳过的后续帧在匹配前返回。
 * 4. <b>降采样并准备匹配缓存</b>：按点数保护和预算生成观测点集，并分配最近邻、平面及残差缓存。
 * 5. <b>执行激光更新并评估跟踪状态</b>：迭代调用 ObsModel，记录更新结果并按配置调整速度传播策略。
 * 6. <b>按关键帧条件维护地图与负载策略</b>：创建必要的关键帧，再用本帧耗时、延迟和健康度更新降载状态。
 * 7. <b>重建高频状态并返回帧输出</b>：从激光更新后的状态重放缓存 IMU，完成显示和统计。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 7”对应，可按阶段定位源码。
 *
 * @note 各阶段中的早退分支不会继续执行后续阶段；首帧建图也会直接返回 kOutput。
 * kOutput 表示本帧有前端输出，不等同于 LastUpdateAccepted()、跟踪健康或外部定位有效。
 * 地图增量更新由 MakeKF() 触发，普通帧不会无条件写入地图。
 *
 * @return kNoData：未同步；kConsumed：已消费但无帧输出；kOutput：产生前端帧输出。
 */
LaserMapping::RunStatus LaserMapping::RunDetailed() {
    // 阶段 1：同步输入并检查连续性。
    const bool profiling_enabled = profiling::ComputeProfilingEnabled();
    profiling::Stopwatch outer_profile_timer(profiling_enabled);
    profiling::Stopwatch sync_profile_timer(profiling_enabled);
    // SyncPackages()只在IMU已经覆盖当前Lidar扫描结束时间时才会成功。
    // 因此这里处理的可能不是最新进入缓存的点云，而是第一帧已经等到足够IMU的点云。
    if (!SyncPackages()) {
        return RunStatus::kNoData;
    }
    const profiling::TimingSample sync_timing = sync_profile_timer.Stop();

    if (measures_.imu_.empty()) {
        if (!p_imu_->IsIMUInited()) p_imu_->Reset();
        ++pre_imu_drop_count_;
        last_tracking_healthy_ = false;
        debug_event::ReportState("lio_missing_imu", true,
                                 "LIO 雷达帧缺少覆盖该帧的 IMU 数据",
                                 "LIO IMU 数据覆盖已恢复",
                                 std::chrono::milliseconds(500));
        return RunStatus::kConsumed;
    }
    debug_event::ReportState("lio_missing_imu", false,
                             "LIO 雷达帧缺少覆盖该帧的 IMU 数据",
                             "LIO IMU 数据覆盖已恢复",
                             std::chrono::milliseconds(500));

    const double lidar_gap =
        last_lidar_time_ > 0.0 ? measures_.lidar_begin_time_ - last_lidar_time_ : 0.0;
    if (lidar_gap > 0.5) {
        LOG(ERROR) << "检测到雷达断流，时长：" << lidar_gap
                   << "；跳过不连续帧并重置 IMU 积分衔接";
        std::ostringstream message;
        message << "雷达数据流中断，持续 " << lidar_gap
                << " sec；已跳过当前帧并重置 IMU 积分";
        debug_event::EmitThrottled("lidar_stream_interruption", message.str(),
                                   std::chrono::seconds(1));
        auto safe_state = kf_.GetX();
        safe_state.timestamp_ = measures_.lidar_end_time_;
        kf_.ChangeX(safe_state);
        ResetWheelSpeedIntegrationBridge(measures_.lidar_end_time_);
        p_imu_->ResetIntegrationBridge(measures_.imu_.back(), measures_.lidar_end_time_, safe_state);
        ++integration_reset_generation_;
        RebuildHighFrequencyState();
        last_lidar_time_ = measures_.lidar_begin_time_;
        last_tracking_healthy_ = false;
        return RunStatus::kConsumed;
    }
    last_lidar_time_ = measures_.lidar_begin_time_;

    using BenchClock = std::chrono::steady_clock;
    const auto elapsed_ms = [](const BenchClock::time_point &start) {
        return std::chrono::duration<double, std::milli>(BenchClock::now() - start).count();
    };
    const std::size_t input_points = measures_.scan_ ? measures_.scan_->size() : 0;
    std::size_t self_filter_removed = 0;
    double imu_undistort_ms = 0.0;
    double downsample_ms = 0.0;
    double match_setup_ms = 0.0;
    double scan_match_ms = 0.0;
    double map_update_ms = 0.0;
    profiling::TimingSample allocation_timing;
    profiling::TimingSample imu_timing;
    profiling::TimingSample self_filter_timing;
    profiling::TimingSample selection_timing;
    profiling::TimingSample downsample_timing;
    profiling::TimingSample match_setup_timing;
    profiling::TimingSample scan_match_timing;
    profiling::TimingSample map_update_timing;
    profiling::TimingSample adaptive_timing;
    profiling::TimingSample post_imu_timing;
    observation_evaluations_ = 0;
    const auto emit_pipeline_benchmark = [&](const char* phase, std::size_t output_points) {
        if (!profiling_enabled) return;
        const profiling::TimingSample outer_timing = outer_profile_timer.Stop();
        LOG(INFO) << std::fixed << std::setprecision(6)
                  << "COMPUTE_BENCH_FRAME module=lio_pipeline phase=" << phase
                  << " frame_id=" << measures_.scan_->header.stamp
                  << " timestamp_s=" << measures_.lidar_end_time_
                  << " input_points=" << input_points
                  << " output_points=" << output_points
                  << " imu_samples=" << measures_.imu_.size()
                  << " buffered_imu_samples=" << imu_buffer_.size()
                  << " self_filter_removed=" << self_filter_removed
                  << ' ' << profiling::FormatTimingSample("sync", sync_timing)
                  << ' ' << profiling::FormatTimingSample("allocation", allocation_timing)
                  << ' ' << profiling::FormatTimingSample("imu_undistort", imu_timing)
                  << ' ' << profiling::FormatTimingSample("self_filter", self_filter_timing)
                  << ' ' << profiling::FormatTimingSample("lidar_selection", selection_timing)
                  << ' ' << profiling::FormatTimingSample("downsample", downsample_timing)
                  << ' ' << profiling::FormatTimingSample("match_setup", match_setup_timing)
                  << ' ' << profiling::FormatTimingSample("scan_match", scan_match_timing)
                  << ' ' << profiling::FormatTimingSample("map_update", map_update_timing)
                  << ' ' << profiling::FormatTimingSample("adaptive_control", adaptive_timing)
                  << ' ' << profiling::FormatTimingSample("post_imu_catchup", post_imu_timing)
                  << ' ' << profiling::FormatTimingSample("outer", outer_timing);
    };
    const auto emit_benchmark = [&](const char *phase, std::size_t output_points) {
        const double core_update_ms =
            imu_undistort_ms + downsample_ms + match_setup_ms + scan_match_ms + map_update_ms;
        if (profiling_enabled) {
            LOG(INFO) << std::fixed << std::setprecision(6)
                      << "LIO_BENCH_FRAME method=lightning_lm phase=" << phase
                      << " frame_id=" << measures_.scan_->header.stamp
                      << " timestamp_s=" << measures_.lidar_end_time_
                      << " preprocess_ms=" << current_preprocess_ms_
                      << " imu_undistort_ms=" << imu_undistort_ms
                      << " downsample_ms=" << downsample_ms
                      << " match_setup_ms=" << match_setup_ms
                      << " scan_match_ms=" << scan_match_ms
                      << " map_update_ms=" << map_update_ms
                      << " core_update_ms=" << core_update_ms
                      << " total_ms=" << (current_preprocess_ms_ + core_update_ms)
                      << " input_points=" << input_points
                      << " self_filter_removed=" << self_filter_removed
                      << " output_points=" << output_points
                      << " adaptive_step=" << adaptive_lidar_load_controller_.DegradationStep()
                      << " selected_lidars=" << current_lidar_selection_.lidar_ids.size()
                      << " point_stride=" << current_lidar_selection_.point_stride
                      << " point_budget=" << current_lidar_selection_.max_points
                      << " obs_evaluations=" << observation_evaluations_
                      << " effective_features=" << effect_feat_surf_
                      << " tracking_healthy=" << last_tracking_healthy_
                      << " lidar_latency_ms=" << last_lidar_latency_sec_ * 1e3;
        }
        last_frame_processing_ms_ = current_preprocess_ms_ + core_update_ms;
    };

    // 阶段 2：完成IMU处理并筛选可用点云。
    // IMU处理包含两种情况：
    // - 初始化未完成：继续累计IMU均值/方差，并直接返回空点云；
    // - 初始化完成：预测kf_到当前扫描结束时刻，并把点云补偿到扫描结束时刻。
    // Keyframes keep the previous cloud pointer, so allocate a new output instead of clearing it in place.
    profiling::Stopwatch allocation_profile_timer(profiling_enabled);
    scan_undistort_full_.reset(new PointCloudType());
    allocation_timing = allocation_profile_timer.Stop();
    profiling::Stopwatch imu_profile_timer(profiling_enabled);
    const auto imu_start = BenchClock::now();
    const bool imu_was_initialized = p_imu_->IsIMUInited();
    p_imu_->Process(measures_, kf_, scan_undistort_full_);
    if (!imu_was_initialized && p_imu_->IsIMUInited()) {
        RebuildHighFrequencyState();
    }
    imu_undistort_ms = elapsed_ms(imu_start);
    imu_timing = imu_profile_timer.Stop();

    profiling::Stopwatch self_filter_profile_timer(profiling_enabled);
    if (scan_undistort_full_ && !scan_undistort_full_->empty() && self_point_filter_config_.enabled) {
        self_filter_removed = FilterSelfPoints(
            *scan_undistort_full_, self_point_filter_config_, GetInitialLidarRotation().matrix());
    }
    self_filter_timing = self_filter_profile_timer.Stop();

    if (!scan_undistort_full_ || scan_undistort_full_->empty()) {
        LOG(WARNING) << "event=LIO_EMPTY_SCAN 点云为空，跳过当前帧";
        last_tracking_healthy_ = false;
        if (!flg_first_scan_) {
            debug_event::ReportState("lio_empty_scan", true,
                                     "LIO 去畸变后点云为空",
                                     "LIO 点云输出已恢复",
                                     std::chrono::milliseconds(500));
        }
        emit_pipeline_benchmark("empty_scan", 0);
        return RunStatus::kConsumed;
    }
    debug_event::ReportState("lio_empty_scan", false,
                             "LIO 去畸变后点云为空",
                             "LIO 点云输出已恢复",
                             std::chrono::milliseconds(500));
    last_lidar_latency_sec_ = latest_input_sensor_timestamp_ > 0.0
                                  ? std::max(0.0, latest_input_sensor_timestamp_ - measures_.lidar_end_time_)
                                  : 0.0;
    if (adaptive_lidar_load_controller_.IsHardStale(last_lidar_latency_sec_)) {
        ++adaptive_stale_drop_count_;
        last_frame_processing_ms_ = current_preprocess_ms_ + imu_undistort_ms;
        last_tracking_healthy_ = false;
        LOG(WARNING) << "event=LIO_STALE_CORRECTION_DROPPED 匹配前丢弃过期激光校正 age="
                     << last_lidar_latency_sec_ << " sec, hard_deadline="
                     << multi_lidar_config_.adaptive_load.hard_latency_sec;
        std::ostringstream message;
        message << "已丢弃过期激光校正: age_sec="
                << last_lidar_latency_sec_ << ", hard_deadline_sec="
                << multi_lidar_config_.adaptive_load.hard_latency_sec;
        debug_event::ReportState("stale_lidar_correction", true, message.str(),
                                 "激光校正延迟已恢复",
                                 std::chrono::milliseconds(500));
        emit_pipeline_benchmark("hard_stale", 0);
        return RunStatus::kConsumed;
    }
    debug_event::ReportState("stale_lidar_correction", false,
                             "已丢弃过期激光校正",
                             "激光校正延迟已恢复",
                             std::chrono::milliseconds(500));
    profiling::Stopwatch selection_profile_timer(profiling_enabled);
    if (multi_lidar_config_.enabled) {
        // [sensor-lio-observation-subset]
        current_lidar_selection_ = adaptive_lidar_load_controller_.Select(
            current_lidar_stats_, last_lidar_latency_sec_.load());
        scan_undistort_ = SelectLidarPoints(scan_undistort_full_, current_lidar_selection_);
        // [sensor-lio-observation-subset]
        if (!scan_undistort_ || scan_undistort_->empty()) {
            last_tracking_healthy_ = false;
            LOG_EVERY_N(WARNING, 20)
                << "event=LIO_SOURCES_INSUFFICIENT 可用雷达未达到当前定位最低要求，跳过当前帧";
            debug_event::ReportState(
                "insufficient_lidar_sources", true,
                "可用雷达输入未达到定位最低要求",
                "可用雷达输入已恢复",
                std::chrono::milliseconds(500));
            selection_timing = selection_profile_timer.Stop();
            emit_pipeline_benchmark("empty_selection", 0);
            return RunStatus::kConsumed;
        }
        debug_event::ReportState(
            "insufficient_lidar_sources", false,
            "可用雷达输入未达到定位最低要求",
            "可用雷达输入已恢复",
            std::chrono::milliseconds(500));
    } else {
        scan_undistort_ = scan_undistort_full_;
        current_lidar_selection_.lidar_ids = {0};
        current_lidar_selection_.point_stride = 1;
        current_lidar_selection_.degradation_step = 0;
        current_lidar_selection_.max_points = 0;
        current_lidar_selection_.ndt_max_points = 0;
    }
    selection_timing = selection_profile_timer.Stop();

    // 阶段 3：处理首帧建图与固定跳帧。
    // 第一帧没有可匹配的局部地图，因此不做ESKF观测更新，直接把去畸变点云转到世界系作为初始地图。
    if (flg_first_scan_) {
        profiling::Stopwatch initial_map_profile_timer(profiling_enabled);
        const auto initial_map_start = BenchClock::now();
        LOG(INFO) << "event=LIO_FIRST_SCAN 首帧点云 points=" << scan_undistort_->size();

        state_point_ = kf_.GetX();
        scan_down_world_->resize(scan_undistort_->size());
        for (int i = 0; i < scan_undistort_->size(); i++) {
            PointBodyToWorld(scan_undistort_->points[i], scan_down_world_->points[i]);
        }
        ivox_->AddPoints(scan_down_world_->points);

        // 记录第一帧时间，后续用INIT_TIME判断地图是否足够稳定，可以开始正常观测更新/地图筛选。
        first_lidar_time_ = measures_.lidar_end_time_;
        state_point_.timestamp_ = lidar_end_time_;
        flg_first_scan_ = false;
        last_tracking_healthy_ = true;
        map_update_ms = elapsed_ms(initial_map_start);
        map_update_timing = initial_map_profile_timer.Stop();
        RebuildHighFrequencyState();
        emit_benchmark("initialization", scan_undistort_->size());
        emit_pipeline_benchmark("initialization", scan_undistort_->size());
        return RunStatus::kOutput;
    }

    // 可选跳帧：仍然完成了IMU预测和去畸变，但直接返回，跳过后续降采样、地图匹配、ESKF观测更新、关键帧判断和地图更新。
    // 这样UI可以继续显示预测位姿，同时降低前端计算负载。
    if (enable_skip_lidar_) {
        skip_lidar_cnt_++;
        skip_lidar_cnt_ = skip_lidar_cnt_ % skip_lidar_num_;

        if (skip_lidar_cnt_ != 0) {
            // 更新UI中的内容
            if (ui_) {
                ui_->UpdateNavState(kf_.GetX());
                ui_->UpdateScan(scan_undistort_, kf_.GetX().GetPose());
            }

            emit_pipeline_benchmark("fixed_skip", scan_undistort_->size());
            return RunStatus::kConsumed;
        }
    }

    if (!profiling::ReduceNonessentialOverhead()) {
        LOG(INFO) << "=============================";
        LOG(INFO) << "event=LIO_SCAN_TIME LIO 点云时间 beg: " << std::setprecision(14)
                  << measures_.lidar_begin_time_ << ", end: " << measures_.lidar_end_time_;
    }

    // 阶段 4：降采样并准备匹配缓存。
    // 首帧后的时间阈值只控制 MapIncremental 的邻域筛选分支，并非 IMU 初始化完成标志。
    flg_EKF_inited_ = (measures_.lidar_begin_time_ - first_lidar_time_) >= fasterlio::INIT_TIME;

    // 对当前去畸变点云降采样，后续匹配和建图都使用scan_down_lidar_，避免逐点处理原始大点云。
    profiling::Stopwatch downsample_profile_timer(profiling_enabled);
    const auto downsample_start = BenchClock::now();
    if (multi_lidar_config_.enabled) {
        scan_down_lidar_ = DownsamplePreservingSource(scan_undistort_, filter_size_scan_);
    } else {
        voxel_scan_.setInputCloud(scan_undistort_);
        voxel_scan_.filter(*scan_down_lidar_);
    }

    // if (options_.proj_kfs_) {
    //     ProjectKFs();
    // }

    int cur_pts = scan_down_lidar_->size();

    // 如果yaml配置的体素分辨率导致点数过少，则临时用0.1m重新降采样。
    // 这是一个保护分支：尝试增加参与匹配的点数。
    if (cur_pts < (scan_undistort_->size() * 0.1) || cur_pts < options_.min_pts) {
        // 降采样太狠了,有效点数不够，用0.1分辨率代替
        // LOG(INFO) << "too few points, using 0.1 resol";
        if (multi_lidar_config_.enabled) {
            scan_down_lidar_ = DownsamplePreservingSource(scan_undistort_, 0.1);
        } else {
            auto v = voxel_scan_;
            v.setLeafSize(0.1, 0.1, 0.1);
            v.setInputCloud(scan_undistort_);
            v.filter(*scan_down_lidar_);
        }

        // LOG(INFO) << "Now pts: " << scan_down_lidar_->size() << ", before: " << cur_pts;
        cur_pts = scan_down_lidar_->size();
    }
    // [sensor-lio-point-cap]
    scan_down_lidar_ = SampleSpatiallyBalanced(scan_down_lidar_, current_lidar_selection_.max_points);
    cur_pts = scan_down_lidar_->size();
    // [sensor-lio-point-cap]
    downsample_ms = elapsed_ms(downsample_start);
    downsample_timing = downsample_profile_timer.Stop();

    // 极端情况下仍然点数不足，继续匹配会让最近邻和平面拟合没有意义，直接跳过。
    if (cur_pts < 5) {
        LOG(WARNING) << "event=LIO_SPARSE_SCAN 点数过少，跳过当前帧 points=" << scan_undistort_->size() << ", "
                     << scan_down_lidar_->size();
        last_tracking_healthy_ = false;
        emit_pipeline_benchmark("too_few_downsampled", scan_down_lidar_->size());
        return RunStatus::kConsumed;
    }

    profiling::Stopwatch match_setup_profile_timer(profiling_enabled);
    const auto match_setup_start = BenchClock::now();
    scan_down_world_->resize(cur_pts);
    nearest_points_.resize(cur_pts);

    // 按当前帧点数预分配观测模型缓存，ObsModel()中会复用这些数组保存最近邻、残差和平面。
    residuals_.resize(cur_pts, 0);
    point_selected_surf_.resize(cur_pts, 1);
    point_selected_icp_.resize(cur_pts, 1);
    plane_coef_.resize(cur_pts, Vec4f::Zero());

    // 保存预测状态，后面用来统计Lidar观测更新带来的位姿修正量。
    auto pred_state = kf_.GetX();
    match_setup_ms = elapsed_ms(match_setup_start);
    match_setup_timing = match_setup_profile_timer.Stop();
    // pred_state.pos_ = state_point_.pos_;  // 假定位置不动行不行,防止速度漂移
    // kf_.ChangeX(pred_state);

    // 阶段 5：执行激光更新并评估跟踪状态。
    // Lidar观测更新：ESKF内部会多次调用ObsModel()，构造点面/点点残差的HTH和HTr。
    profiling::Stopwatch scan_match_profile_timer(profiling_enabled);
    const auto scan_match_start = BenchClock::now();
    kf_.Update(ESKF::ObsType::LIDAR, 1.0);

    // 更新当前Lidar帧结束时刻的前端状态，供建图、关键帧和外部查询使用。
    state_point_ = kf_.GetX();
    state_point_.timestamp_ = measures_.lidar_end_time_;
    if (profiling::CausalTraceEnabled()) {
        profiling::CausalEvent event;
        event.kind = "lidar_update"; event.source = "lio";
        event.stamp = state_point_.timestamp_; event.prior_stamp = pred_state.timestamp_;
        event.frame_id = scan_undistort_->header.stamp;
        event.before_v = ImuVelocityToBody(GetImuToBodyRotation(),
                                          pred_state.rot_.inverse() * pred_state.vel_).x();
        event.after_v = ImuVelocityToBody(GetImuToBodyRotation(),
                                         state_point_.rot_.inverse() * state_point_.vel_).x();
        event.position_delta = (state_point_.pos_ - pred_state.pos_).norm();
        event.yaw_delta = std::remainder(state_point_.rot_.angleZ<double>() - pred_state.rot_.angleZ<double>(), 2*M_PI);
        event.accepted = kf_.LastUpdateAccepted();
        profiling::RecordCausalEvent(event);
    }
    last_tracking_healthy_ = kf_.LastUpdateAccepted() && effect_feat_surf_ >= 20 && current_max_imu_gap_ <= 0.25 &&
                             state_point_.pos_.allFinite() && state_point_.rot_.matrix().allFinite();

    // 统计本次观测更新相对IMU预测的修正量，主要用于日志和异常诊断。
    const double delta_translation = (pred_state.pos_ - state_point_.pos_).norm();
    const double delta_rotation_deg = (pred_state.rot_.inverse() * state_point_.rot_).log().norm() * 180.0 / M_PI;
    const double delta_velocity = (pred_state.vel_ - state_point_.vel_).norm();

    const double current_speed = state_point_.vel_.norm();

    if (adaptive_velocity_propagation_ && kf_.LastUpdateAccepted()) {
        if (!velocity_innovation_initialized_) {
            velocity_innovation_ema_ = delta_translation;
            velocity_innovation_initialized_ = true;
        } else {
            velocity_innovation_ema_ =
                (1.0 - velocity_innovation_ema_alpha_) * velocity_innovation_ema_ +
                velocity_innovation_ema_alpha_ * delta_translation;
        }
        if (velocity_propagation_cooldown_remaining_ > 0) {
            --velocity_propagation_cooldown_remaining_;
        }

        bool requested = velocity_propagation_active_;
        const char *transition_reason = "innovation threshold";
        if (requested) {
            ++velocity_propagation_active_updates_;
            if (velocity_innovation_ema_ < velocity_innovation_disable_threshold_) {
                requested = false;
            } else if (velocity_propagation_max_active_updates_ > 0 &&
                       velocity_propagation_active_updates_ >=
                           velocity_propagation_max_active_updates_) {
                requested = false;
                transition_reason = "active-update safety limit";
                velocity_propagation_cooldown_remaining_ =
                    velocity_propagation_cooldown_updates_;
                velocity_propagation_safety_lockout_ = true;
            }
        } else {
            velocity_propagation_active_updates_ = 0;
            if (velocity_propagation_safety_lockout_ &&
                velocity_innovation_ema_ < velocity_innovation_disable_threshold_) {
                velocity_propagation_safety_lockout_ = false;
            }
            if (!velocity_propagation_safety_lockout_ &&
                velocity_propagation_cooldown_remaining_ == 0 &&
                velocity_innovation_ema_ > velocity_innovation_enable_threshold_) {
                requested = true;
            }
        }
        if (requested != velocity_propagation_active_) {
            velocity_propagation_active_ = requested;
            kf_.SetPropagateVelocity(requested);
            LOG(WARNING) << "event=LIO_VELOCITY_PROPAGATION 自适应速度递推 enabled=" << (requested ? "enabled" : "disabled")
                         << ", reason: " << transition_reason
                         << ", lidar innovation EMA: " << velocity_innovation_ema_;
        }
    }

    scan_match_ms = elapsed_ms(scan_match_start);
    scan_match_timing = scan_match_profile_timer.Stop();

    if (!profiling::ReduceNonessentialOverhead()) {
        LOG(INFO) << "event=LIO_MATCH_STATS 激光惯性匹配统计 In num: " << scan_undistort_->points.size()
                  << " down " << cur_pts << " Map grid num: " << ivox_->NumValidGrids()
                  << " effect num : " << effect_feat_surf_ << ", " << effect_feat_icp_;
        LOG(INFO) << "event=LIO_POSE_INCREMENT 位姿增量 delta trans: " << (pred_state.pos_ - state_point_.pos_).transpose()
                  << ", ang: " << delta_rotation_deg;
    }
    // LOG(INFO) << "P diag: " << kf_.GetP().diagonal().transpose();

    // Vec3d v_from_last = (state_point_.pos_ - last_state.pos_) / (state_point_.timestamp_ - last_state.timestamp_);
    // LOG(INFO) << "v from last: " << v_from_last.transpose();

    // if (delta_velocity > 1.0 || current_speed > 4.0) {
    //     LOG(ERROR) << "detected very large vel change, last: " << last_state.vel_.transpose()
    //                << ", pred: " << pred_state.vel_.transpose() << ", cur:" << state_point_.vel_.transpose();
    //     LOG(ERROR) << "please check";
    // }

    // 阶段 6：按关键帧条件维护地图与负载策略。
    // keyframes - 智能关键帧创建决策
    // 只有创建关键帧时才会调用MakeKF()，而MakeKF()内部会把当前帧点云增量加入IVox地图。
    // 因此关键帧阈值也间接控制了局部地图更新频率。
    profiling::Stopwatch map_update_profile_timer(profiling_enabled);
    const auto map_update_start = BenchClock::now();
    if (last_kf_ == nullptr) {
        MakeKF();  // 第一个关键帧：直接创建
    } else {
        SE3 last_pose = last_kf_->GetLIOPose();  // 上一关键帧的LIO位姿
        SE3 cur_pose = state_point_.GetPose();   // 当前帧的LIO位姿

        // 条件1：空间变化足够大（运动显著）
        if ((last_pose.translation() - cur_pose.translation()).norm() > options_.kf_dis_th_ ||    // 平移距离超过阈值
            (last_pose.so3().inverse() * cur_pose.so3()).log().norm() > options_.kf_angle_th_) {  // 旋转角度超过阈值
            MakeKF();
        } else if ((last_pose.so3().inverse() * cur_pose.so3()).log().norm() > 1.0 * M_PI / 180.0) {
            // MapIncremental();
        }
        // 条件2：时间间隔过长（定位模式下的时间保险）
        else if (!options_.is_in_slam_mode_ && (state_point_.timestamp_ - last_kf_->GetState().timestamp_) > 2.0) {
            MakeKF();  // 非SLAM模式下，超过2秒强制创建关键帧，防止长时间无关键帧
        }
    }
    map_update_ms = elapsed_ms(map_update_start);
    map_update_timing = map_update_profile_timer.Stop();
    emit_benchmark("tracking", scan_down_lidar_->size());
    profiling::Stopwatch adaptive_profile_timer(profiling_enabled);
    const int old_adaptive_step = adaptive_lidar_load_controller_.DegradationStep();
    adaptive_lidar_load_controller_.Observe(
        last_frame_processing_ms_ * 1e-3, last_lidar_latency_sec_, last_tracking_healthy_);
    const int new_adaptive_step = adaptive_lidar_load_controller_.DegradationStep();
    if (new_adaptive_step != old_adaptive_step) {
        LOG(WARNING) << "event=LIO_ADAPTIVE_LOAD_CHANGED 自适应雷达负载级别变化 from_step=" << old_adaptive_step << " to_step="
                     << new_adaptive_step << ", processing_ms=" << last_frame_processing_ms_
                     << ", latency_ms=" << last_lidar_latency_sec_ * 1e3
                     << ", tracking_healthy=" << last_tracking_healthy_;
        std::ostringstream message;
        message << "自适应雷达负载级别变化: " << old_adaptive_step
                << " -> " << new_adaptive_step
                << ", processing_ms=" << last_frame_processing_ms_
                << ", latency_ms=" << last_lidar_latency_sec_ * 1e3
                << ", tracking_healthy=" << last_tracking_healthy_;
        debug_event::EmitThrottled("adaptive_lidar_load_step", message.str(),
                                   std::chrono::seconds(1));
    }
    adaptive_timing = adaptive_profile_timer.Stop();

    // 阶段 7：重建高频状态并返回帧输出。
    // 重建后续高频输出使用的 ESKF 状态；UI 也可读取这份状态。
    // kf_只到当前Lidar结束时刻；imu_buffer_中可能还有更晚的IMU，所以从kf_继续预测到最新IMU。
    profiling::Stopwatch post_imu_profile_timer(profiling_enabled);
    RebuildHighFrequencyState();
    post_imu_timing = post_imu_profile_timer.Stop();

    if (ui_) {
        // 显示当前帧降采样点云和Lidar更新后的位姿。
        ui_->UpdateScan(scan_down_lidar_, state_point_.GetPose());
    }

    if (!profiling::ReduceNonessentialOverhead()) {
        LOG(INFO) << "event=LIO_STATE LIO 状态 position=" << state_point_.pos_.transpose() << ", yaw "
                  << state_point_.rot_.angleZ<double>() * 180 / M_PI
                  << ", vel: " << state_point_.vel_.transpose()
                  << ", bg: " << state_point_.bg_.transpose()
                  << ", ba: " << state_point_.ba_.transpose()
                  << ", grav: " << state_point_.grav_.transpose()
                  << ", grav norm: " << state_point_.grav_.norm();
    }

    emit_pipeline_benchmark("tracking", scan_down_lidar_->size());

    return RunStatus::kOutput;
}

void LaserMapping::ApplyHighFrequencyStaticHold() {
    if (high_frequency_static_hold_) SetIMUVelocity(Vec3d::Zero());
}

void LaserMapping::SetIMUStaticHold(bool active) {
    const bool changed = active != high_frequency_static_hold_;
    const bool trace = changed && profiling::CausalTraceEnabled();
    const auto before = trace ? kf_imu_.GetX() : NavState{};
    high_frequency_static_hold_ = active;
    ApplyHighFrequencyStaticHold();
    if (trace) {
        const auto after = kf_imu_.GetX();
        profiling::CausalEvent event;
        event.kind = "static_transition"; event.source = "imu";
        event.stamp = after.timestamp_; event.prior_stamp = before.timestamp_;
        event.before_v = ImuVelocityToBody(GetImuToBodyRotation(), before.rot_.inverse() * before.vel_).x();
        event.after_v = ImuVelocityToBody(GetImuToBodyRotation(), after.rot_.inverse() * after.vel_).x();
        event.hold = active;
        profiling::RecordCausalEvent(event);
    }
}

/**
 * @brief 以当前激光状态为起点重建高频 IMU 预测。
 *
 * @par 主要流程
 * 1. <b>复制校正状态及轮速进度</b>：复制 kf_，先施加静止保持，再同步轮速已融合时间戳。
 * 2. <b>重放尚未覆盖的IMU区间</b>：利用跨帧端点组成输入，仅推进高频状态之后的区间。
 * 3. <b>保存积分桥接并记录结果</b>：保留下一条实时 IMU 所需端点，按配置记录重建事件。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 3”对应，可按阶段定位源码。
 *
 * @note kf_ 保持激光帧状态，重放只修改 kf_imu_；PredictTo() 防止帧尾区间重复积分。
 * 静止保持在重放前和每次成功预测后执行，避免已复制的速度先进入位置积分。
 */
void LaserMapping::RebuildHighFrequencyState() {
    // 阶段 1：复制校正状态及轮速进度。
    const bool trace = profiling::CausalTraceEnabled();
    const auto previous = trace ? kf_imu_.GetX() : NavState{};
    kf_imu_ = kf_;
    // Clear the copied LIO velocity before replay, not just before publication:
    // otherwise buffered samples can already integrate it into position.
    ApplyHighFrequencyStaticHold();
    {
        std::lock_guard<std::mutex> lock(wheel_speed_mutex_);
        last_imu_filter_wheel_timestamp_ = last_lidar_filter_wheel_timestamp_;
    }
    // 阶段 2：重放尚未覆盖的IMU区间。
    auto previous_imu = last_synchronized_imu_;
    for (const auto &imu : imu_buffer_) {
        if (previous_imu && imu->timestamp <= previous_imu->timestamp) continue;
        // kf_ already covers the scan end, including the frame-tail IMU gap.
        // Match LIO's two-endpoint input, but integrate only from the state epoch.
        Vec3d raw_acc = imu->linear_acceleration;
        Vec3d gyro = imu->angular_velocity;
        if (previous_imu && previous_imu->timestamp <= kf_imu_.GetX().timestamp_) {
            raw_acc = 0.5 * (previous_imu->linear_acceleration + raw_acc);
            gyro = 0.5 * (previous_imu->angular_velocity + gyro);
        }
        const Vec3d acc = p_imu_->ScaleAccelerationForPrediction(raw_acc);
        auto& offline_trace = profiling::OfflinePredictionTrace::Instance();
        const auto before = offline_trace.Enabled() ? kf_imu_.GetX() : NavState{};
        if (kf_imu_.PredictTo(imu->timestamp, p_imu_->Q_, gyro, acc)) {
            const auto predicted = offline_trace.Enabled() ? kf_imu_.GetX() : NavState{};
            ApplyWheelSpeedObservation(kf_imu_, imu->timestamp,
                                       last_imu_filter_wheel_timestamp_, true, "imu_replay");
            ApplyHighFrequencyStaticHold();
            if (offline_trace.Enabled()) offline_trace.Record("imu_replay", before, predicted,
                kf_imu_.GetX(), imu->linear_acceleration, acc, gyro,
                kf_imu_.PropagateVelocity(), high_frequency_static_hold_);
        }
        previous_imu = imu;
    }
    // 阶段 3：保存积分桥接并记录结果。
    high_frequency_previous_imu_ = previous_imu;
    if (trace) {
        const auto current = kf_imu_.GetX();
        profiling::CausalEvent event;
        event.kind = "hf_rebuild"; event.source = "lio_to_imu";
        event.stamp = current.timestamp_; event.prior_stamp = previous.timestamp_;
        event.input_stamp = kf_.GetX().timestamp_;
        event.before_v = ImuVelocityToBody(GetImuToBodyRotation(), previous.rot_.inverse() * previous.vel_).x();
        event.after_v = ImuVelocityToBody(GetImuToBodyRotation(), current.rot_.inverse() * current.vel_).x();
        event.position_delta = (current.pos_ - previous.pos_).norm();
        event.yaw_delta = std::remainder(current.rot_.angleZ<double>() - previous.rot_.angleZ<double>(), 2*M_PI);
        event.hold = high_frequency_static_hold_;
        profiling::RecordCausalEvent(event);
    }
}

void LaserMapping::ProjectKFs(CloudPtr cloud, int size_limit) {
    if (!options_.proj_kfs_ || !cloud || size_limit <= 0 || proj_kfs_.empty()) return;
    auto state = kf_.GetX();
    SE3 pose_cur(state.rot_, state.pos_);
    pose_cur = pose_cur.inverse();

    for (auto kf : proj_kfs_) {
        // LOG(INFO) << "projecting kf: " << kf->GetID();
        // if (last_kf_) {
        // auto kf = last_kf_;
        SE3 pose = pose_cur * kf->GetLIOPose();

        int cnt = 0;
        for (auto &pt : kf->GetCloud()->points) {
            if (cnt >= size_limit) break;
            Vec3d p = pose * ToVec3d(pt);
            PointType pcl_pt;

            pcl_pt.x = p.x();
            pcl_pt.y = p.y();
            pcl_pt.z = p.z();
            pcl_pt.intensity = pt.intensity;
            pcl_pt.tag = pt.tag;

            cloud->push_back(pcl_pt);
            cnt++;
        }
        // }
    }
}

/**
 * @brief 创建当前Lidar帧对应的关键帧，并维护关键帧列表与局部地图。
 * @details 关键帧会继承当前ESKF状态；优化位姿优先沿用上一关键帧的优化位姿递推。
 *          SLAM 模式下保存到全局关键帧序列；两种模式均增量更新 IVox。
 * @par 主要流程
 * 1. 创建关键帧并递推优化位姿。
 * 2. 记录状态并按模式保存关键帧。
 * 3. 更新最新关键帧及局部地图。
 * 4. 按配置维护投影关键帧队列。
 */
void LaserMapping::MakeKF() {
    // 阶段 1：创建关键帧并递推优化位姿。
    Keyframe::Ptr kf = std::make_shared<Keyframe>(kf_id_++, scan_undistort_, state_point_);

    if (last_kf_) {
        // opt pose 用之前的递推
        SE3 delta = last_kf_->GetLIOPose().inverse() * kf->GetLIOPose();
        // 基于上一关键帧的优化位姿递推当前关键帧的优化位姿
        kf->SetOptPose(last_kf_->GetOptPose() * delta);
    } else {
        // 第一个关键帧：优化位姿直接使用LIO位姿
        kf->SetOptPose(kf->GetLIOPose());
    }

    // 阶段 2：记录状态并按模式保存关键帧。
    kf->SetState(state_point_);

    // 记录关键帧创建信息
    if (!profiling::ReduceNonessentialOverhead()) {
        LOG(INFO) << "event=LIO_KEYFRAME 创建 LIO 关键帧 id=" << kf->GetID()
                  << ", state: " << state_point_.pos_.transpose()
                  << ", kf opt pose: " << kf->GetOptPose().translation().transpose()
                  << ", lio pose: " << kf->GetLIOPose().translation().transpose()
                  << ", time: " << std::setprecision(14) << state_point_.timestamp_;
    }

    // 只在SLAM模式下保存关键帧到列表
    if (options_.is_in_slam_mode_) {
        all_keyframes_.emplace_back(kf);
    }

    // 阶段 3：更新最新关键帧及局部地图。
    last_kf_ = kf;

    // 有keyframes时更新local map
    Timer::Evaluate([&, this]() { MapIncremental(); }, "    Incremental Mapping");

    // 阶段 4：按配置维护投影关键帧队列。
    if (!options_.proj_kfs_ || options_.max_proj_kfs_ <= 0) {
        proj_kfs_.clear();
        return;
    }

    // 更新project kfs
    if (proj_kfs_.size() >= options_.max_proj_kfs_) {
        auto last = proj_kfs_.back();

        SE3 delta = last->GetLIOPose().inverse() * kf->GetLIOPose();

        if (delta.translation().norm() < 3 || delta.so3().log().norm() < 20 / 180 * M_PI) {
            // proj_kfs_.pop_back();
        } else {
            proj_kfs_.pop_front();
            proj_kfs_.emplace_back(kf);
        }
    } else {
        proj_kfs_.emplace_back(kf);
    }

    // for (auto &kf : proj_kfs_) {
    //     LOG(INFO) << "proj kf: " << kf->GetID();
    // }
}

bool LaserMapping::EnqueueCloud(double timestamp, CloudPtr cloud, const MultiLidarFrameStats *stats,
                                double preprocess_ms) {
    if (!cloud || cloud->empty()) {
        return false;
    }
    if (timestamp < last_timestamp_lidar_) {
        LOG(ERROR) << "event=LIO_TIMESTAMP_ROLLBACK 融合雷达时间戳回退，丢弃当前帧 timestamp=" << std::setprecision(14) << timestamp
                   << " < " << last_timestamp_lidar_;
        std::ostringstream message;
        message << "丢弃时间戳回退的融合雷达帧: timestamp="
                << std::setprecision(14) << timestamp
                << ", last_timestamp=" << last_timestamp_lidar_;
        debug_event::EmitThrottled("fused_lidar_timestamp_rollback", message.str(),
                                   std::chrono::seconds(1));
        return false;
    }
    lidar_buffer_.push_back(std::move(cloud));
    time_buffer_.push_back(timestamp);
    preprocess_time_buffer_ms_.push_back(preprocess_ms);
    if (stats) {
        lidar_stats_buffer_.push_back(*stats);
    } else {
        MultiLidarFrameStats single;
        single.begin_time = timestamp;
        single.present_lidar_ids = {multi_lidar_config_.primary_lidar_id};
        single.points_by_lidar[multi_lidar_config_.primary_lidar_id] = lidar_buffer_.back()->size();
        single.merged_points = lidar_buffer_.back()->size();
        lidar_stats_buffer_.push_back(std::move(single));
    }
    last_timestamp_lidar_ = timestamp;
    return true;
}

bool LaserMapping::DrainAssembledFrames() {
    bool enqueued = false;
    FusedLidarFrame frame;
    while (multi_lidar_assembler_.PopReady(frame)) {
        enqueued = EnqueueCloud(frame.stats.begin_time, std::move(frame.cloud), &frame.stats) || enqueued;
    }
    return enqueued;
}

bool LaserMapping::ProcessPointCloud2(const sensor_msgs::msg::PointCloud2::SharedPtr &msg) {
    const int id = multi_lidar_config_.enabled ? multi_lidar_config_.primary_lidar_id : 0;
    return ProcessPointCloud2(msg, id);
}

bool LaserMapping::ProcessPointCloud2(const sensor_msgs::msg::PointCloud2::SharedPtr &msg, int lidar_id) {
    UL lock(mtx_buffer_);
    bool accepted = false;
    double preprocess_ms = 0.0;
    Timer::Evaluate(
        [&, this]() {
            ++scan_count_;
            const double timestamp = ToSec(msg->header.stamp);
            CloudPtr cloud(new PointCloudType());
            const auto preprocess_start = std::chrono::steady_clock::now();
            preprocess_->Process(msg, cloud);
            preprocess_ms = std::chrono::duration<double, std::milli>(
                                std::chrono::steady_clock::now() - preprocess_start)
                                .count();
            // PointCloudPreprocess stores per-point relative time, but not every
            // handler preserves the ROS header in the internal PCL cloud.  The
            // localization pipeline reads this header as an absolute nanosecond
            // timestamp, so propagate it explicitly at the input boundary.
            cloud->header.stamp = static_cast<std::uint64_t>(std::llround(timestamp * 1e9));
            if (multi_lidar_config_.enabled) {
                accepted = multi_lidar_assembler_.AddCloud(lidar_id, timestamp, cloud);
                DrainAssembledFrames();
            } else {
                accepted = EnqueueCloud(timestamp, cloud, nullptr, preprocess_ms);
            }
        },
        "Preprocess (Standard)");
    return accepted;
}

bool LaserMapping::ProcessPointCloud2(const livox_ros_driver2::msg::CustomMsg::SharedPtr &msg) {
    const int id = multi_lidar_config_.enabled ? multi_lidar_config_.primary_lidar_id : 0;
    return ProcessPointCloud2(msg, id);
}

bool LaserMapping::ProcessPointCloud2(const livox_ros_driver2::msg::CustomMsg::SharedPtr &msg, int lidar_id) {
    UL lock(mtx_buffer_);
    bool accepted = false;
    double preprocess_ms = 0.0;
    Timer::Evaluate(
        [&, this]() {
            ++scan_count_;
            const double timestamp = ToSec(msg->header.stamp);
            CloudPtr cloud(new PointCloudType());
            const auto preprocess_start = std::chrono::steady_clock::now();
            preprocess_->Process(msg, cloud);
            preprocess_ms = std::chrono::duration<double, std::milli>(
                                std::chrono::steady_clock::now() - preprocess_start)
                                .count();
            cloud->header.stamp = static_cast<std::uint64_t>(std::llround(timestamp * 1e9));
            if (multi_lidar_config_.enabled) {
                accepted = multi_lidar_assembler_.AddCloud(lidar_id, timestamp, cloud);
                DrainAssembledFrames();
            } else {
                accepted = EnqueueCloud(timestamp, cloud, nullptr, preprocess_ms);
            }
        },
        "Preprocess (Livox)");
    return accepted;
}

bool LaserMapping::ProcessPointCloud2(CloudPtr cloud) {
    const int id = multi_lidar_config_.enabled ? multi_lidar_config_.primary_lidar_id : 0;
    return ProcessPointCloud2(std::move(cloud), id);
}

bool LaserMapping::ProcessPointCloud2(CloudPtr cloud, int lidar_id) {
    UL lock(mtx_buffer_);
    if (!cloud) return false;
    const double timestamp = math::ToSec(cloud->header.stamp);
    // 多雷达模式：先组帧，再入队
    if (multi_lidar_config_.enabled) {
        const bool accepted = multi_lidar_assembler_.AddCloud(lidar_id, timestamp, cloud);
        DrainAssembledFrames();
        return accepted;
    }
    // 单雷达模式：直接入队
    return EnqueueCloud(timestamp, std::move(cloud));
}

void LaserMapping::FlushMultiLidar() {
    UL lock(mtx_buffer_);
    if (!multi_lidar_config_.enabled) return;
    multi_lidar_assembler_.Flush();
    DrainAssembledFrames();
}

/**
 * @brief 从缓存组装一帧激光及其可消费的 IMU 样本。
 *
 * @par 主要流程
 * 1. <b>检查输入缓存</b>：任一输入队列为空时保留当前进度并返回。
 * 2. <b>确定当前激光时间窗口</b>：首次取队首点云并估计扫描结束时刻，等待期间复用该窗口。
 * 3. <b>等待覆盖并消费IMU</b>：最新 IMU 到达扫描末后，按循环边界取出样本并维护跨帧端点。
 * 4. <b>记录间隔并移出激光帧</b>：计算批内最大 IMU 间隔，同步弹出激光及其元数据缓存。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 4”对应，可按阶段定位源码。
 *
 * @note 返回 true 只表示该激光帧已消费，不保证 measures_.imu_ 非空；RunDetailed() 还会检查。
 * 等待覆盖时 lidar_pushed_ 保留当前时间窗口；点内 time 由毫秒转换为秒。
 *
 * @return true 表示组装并消费了当前激光帧，false 表示继续等待。
 */
bool LaserMapping::SyncPackages() {
    // 阶段 1：检查输入缓存。
    if (lidar_buffer_.empty() || imu_buffer_.empty()) {
        return false;
    }

    // 阶段 2：确定当前激光时间窗口。
    // 准备一帧激光扫描窗口。
    if (!lidar_pushed_) {
        measures_.scan_ = lidar_buffer_.front();
        measures_.lidar_begin_time_ = time_buffer_.front();
        current_preprocess_ms_ =
            preprocess_time_buffer_ms_.empty() ? 0.0 : preprocess_time_buffer_ms_.front();
        current_lidar_stats_ = lidar_stats_buffer_.empty() ? MultiLidarFrameStats() : lidar_stats_buffer_.front();

        if (measures_.scan_->points.size() <= 1) {
            LOG(WARNING) << "event=LIO_INPUT_SPARSE 输入点云过少";
            lidar_end_time_ = measures_.lidar_begin_time_ + lidar_mean_scantime_;
        } else if (measures_.scan_->points.back().time / double(1000) < 0.5 * lidar_mean_scantime_) {
            lidar_end_time_ = measures_.lidar_begin_time_ + lidar_mean_scantime_;
        } else {
            scan_num_++;
            lidar_end_time_ = measures_.lidar_begin_time_ + measures_.scan_->points.back().time / double(1000);

            lidar_mean_scantime_ +=
                (measures_.scan_->points.back().time / double(1000) - lidar_mean_scantime_) / scan_num_;

            if ((lidar_end_time_ - measures_.lidar_begin_time_) > 5 * lo::lidar_time_interval) {
                // 点内时间异常
                lidar_end_time_ = measures_.lidar_begin_time_ + lo::lidar_time_interval;
                lidar_mean_scantime_ = lo::lidar_time_interval;
            }
        }

        lo::lidar_time_interval = lidar_mean_scantime_;

        // LOG(INFO) << "recompute lidar end time: " << std::setprecision(14) << lidar_end_time_;
        measures_.lidar_end_time_ = lidar_end_time_;
        current_lidar_stats_.begin_time = measures_.lidar_begin_time_;
        current_lidar_stats_.end_time = measures_.lidar_end_time_;
        lidar_pushed_ = true;
    }

    // 阶段 3：等待覆盖并消费IMU。
    // [lio-wait-for-imu]
    if (last_timestamp_imu_ < lidar_end_time_) {
        return false;
    }
    // [lio-wait-for-imu]

    // 将 IMU 数据写入同步包并从缓冲队列移出。
    // 最新 IMU 覆盖扫描末才到这里；严格大于末时刻的消息留在队列中。
    // 若初始队首恰等于扫描末，外层 < 条件不会进入；不能将 true 理解为必有 IMU。
    // [sensor-sync-consume-imu]
    double imu_time = imu_buffer_.front()->timestamp;
    measures_.imu_.clear();
    while ((!imu_buffer_.empty()) && (imu_time < lidar_end_time_)) {
        imu_time = imu_buffer_.front()->timestamp;
        if (imu_time > lidar_end_time_) {
            break;
        }

        measures_.imu_.push_back(imu_buffer_.front());
        last_synchronized_imu_ = imu_buffer_.front();

        imu_buffer_.pop_front();
    }
    // [sensor-sync-consume-imu]

    // 阶段 4：记录间隔并移出激光帧。
    current_max_imu_gap_ = 0.0;
    for (std::size_t i = 1; i < measures_.imu_.size(); ++i) {
        current_max_imu_gap_ =
            std::max(current_max_imu_gap_, measures_.imu_[i]->timestamp - measures_.imu_[i - 1]->timestamp);
    }

    // [sensor-sync-consume-lidar]
    lidar_buffer_.pop_front();
    time_buffer_.pop_front();
    if (!preprocess_time_buffer_ms_.empty()) preprocess_time_buffer_ms_.pop_front();
    if (!lidar_stats_buffer_.empty()) lidar_stats_buffer_.pop_front();
    lidar_pushed_ = false;
    // [sensor-sync-consume-lidar]

    // LOG(INFO) << "sync: " << std::setprecision(14) << measures_.lidar_begin_time_ << ", " <<
    // measures_.lidar_end_time_;

    return true;
}

/**
 * @brief 筛选关键帧点云并增量写入 IVox 局部地图。
 *
 * @par 主要流程
 * 1. <b>准备两类待插入点集</b>：为需筛选和直接插入的点预留容量。
 * 2. <b>变换并按邻域筛选地图点</b>：转到世界系，结合初始化标志和体素中心距离选择待插入点。
 * 3. <b>写入局部体素地图</b>：将两类结果分别交给 IVox 更新。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 3”对应，可按阶段定位源码。
 *
 * @note 由 MakeKF() 在创建关键帧时调用；首帧建图由 RunDetailed() 独立完成。
 * 本函数使用匹配阶段缓存的 nearest_points_；无邻居或初始时间段内直接保留当前点。
 */
void LaserMapping::MapIncremental() {
    // 阶段 1：准备两类待插入点集。
    PointVector points_to_add;             // 需要添加到地图的点（经过智能下采样筛选）
    PointVector point_no_need_downsample;  // 无需下采样的点（稀疏区域的点，直接添加）

    size_t cur_pts = scan_down_lidar_->size();
    points_to_add.reserve(cur_pts);
    point_no_need_downsample.reserve(cur_pts);

    std::vector<size_t> index(cur_pts);
    for (size_t i = 0; i < cur_pts; ++i) {
        index[i] = i;
    }

    // 阶段 2：变换并按邻域筛选地图点。
    // 此筛选可能导致体素边缘的点较为密集。
    std::for_each(index.begin(), index.end(), [&](const size_t &i) {
        /* transform to world frame */
        PointBodyToWorld(scan_down_lidar_->points[i], scan_down_world_->points[i]);

        /* decide if need add to map */
        PointType &point_world = scan_down_world_->points[i];
        // 智能下采样：根据邻近点信息决定是否需要添加该点到地图
        if (!nearest_points_[i].empty() && flg_EKF_inited_) {
            const PointVector &points_near = nearest_points_[i];

            // 计算当前点所在体素的中心坐标
            Eigen::Vector3f center =
                ((point_world.getVector3fMap() / filter_size_map_min_).array().floor() + 0.5) * filter_size_map_min_;

            // 计算最近邻点到体素中心的距离
            Eigen::Vector3f dis_2_center = points_near[0].getVector3fMap() - center;

            // 如果最近邻点距离体素中心较远，说明该区域点云稀疏，直接添加点无需下采样
            if (fabs(dis_2_center.x()) > 0.5 * filter_size_map_min_ &&
                fabs(dis_2_center.y()) > 0.5 * filter_size_map_min_ &&
                fabs(dis_2_center.z()) > 0.5 * filter_size_map_min_) {
                point_no_need_downsample.emplace_back(point_world);
                return;
            }

            // 检查体素内是否已有更靠近中心的点（密集区域下采样）
            bool need_add = true;
            float dist = math::calc_dist(point_world.getVector3fMap(), center);  // 当前点到体素中心的距离
            if (points_near.size() >= fasterlio::NUM_MATCH_POINTS) {             // 只在邻近点足够多时进行下采样
                for (int readd_i = 0; readd_i < fasterlio::NUM_MATCH_POINTS; readd_i++) {
                    if (math::calc_dist(points_near[readd_i].getVector3fMap(), center) < dist + 1e-6) {
                        need_add = false;  // 已有更靠近中心的点，当前点无需添加（实现体素内点云去重）
                        break;
                    }
                }
            }

            // 只有需要时才添加到地图（实现自适应下采样）
            if (need_add) {
                points_to_add.emplace_back(point_world);  // 当前 for_each 不使用并行执行策略。
            }
        } else {
            // 初始化阶段或无邻近点时直接添加所有点
            points_to_add.emplace_back(point_world);
        }
    });

    // 阶段 3：写入局部体素地图。
    Timer::Evaluate(
        [&, this]() {
            ivox_->AddPoints(points_to_add);
            ivox_->AddPoints(point_no_need_downsample);
        },
        "    IVox Add Points");
}

// 按量程与入射角计算点面观测信息缩放；关闭噪声模型时返回 1。
double LaserMapping::PointInformationScale(const PointType &point, const Vec3d &plane_normal_world,
                                           const NavState &state) const {
    if (!point_noise_enabled_) return 1.0;
    Vec3d sensor_origin = Vec3d::Zero();
    if (const auto *sensor = multi_lidar_config_.FindLidar(point.lidar_id)) {
        sensor_origin = sensor->t_lidar_to_primary;
    }
    const Vec3d beam_primary = point.getVector3fMap().cast<double>() - sensor_origin;
    const double range = beam_primary.norm();
    if (range < 1e-6) return min_information_scale_;
    const Mat3d R_world_primary = state.rot_.matrix() * offset_R_lidar_fixed_;
    const Vec3d normal_primary = R_world_primary.transpose() * plane_normal_world.normalized();
    const double cos_incidence = std::clamp(normal_primary.dot(beam_primary / range), -1.0, 1.0);
    const double tangential_sigma = range * angular_noise_sigma_rad_;
    const double variance = range_noise_sigma_ * range_noise_sigma_ * cos_incidence * cos_incidence +
                            tangential_sigma * tangential_sigma * (1.0 - cos_incidence * cos_incidence);
    const double reference_variance = noise_reference_sigma_ * noise_reference_sigma_;
    return std::clamp(reference_variance / std::max(variance, 1e-9), min_information_scale_,
                      max_information_scale_);
}

/**
 * @brief 用当前迭代位姿构造激光观测的信息矩阵与残差统计。
 *
 * @par 主要流程
 * 1. <b>更新地图对应关系</b>：变换观测点并搜索最近邻，拟合平面后按距离条件筛选。
 * 2. <b>压缩有效点并检查面约束数量</b>：整理对应点、平面和来源；不足 20 个点面约束则拒绝本轮观测。
 * 3. <b>累加点面观测信息</b>：构造六维位姿雅可比，按噪声缩放与权重累加 HTH 和 HTr。
 * 4. <b>记录点面残差统计</b>：保存平方残差最大值及上中位数，供迭代与诊断使用。
 * 5. <b>按配置叠加点点观测</b>：剔除大于 0.5 m 的点点残差，将其信息累加到同一位姿观测。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 5”对应，可按阶段定位源码。
 *
 * @note 每次调用都重新搜索最近邻；ESKF 迭代期间会重复调用本函数。
 * 可选点点项不能绕过阶段 2 的点面数量门槛；各并行分块按固定顺序归并。
 * lidar_residual_mean_ 沿用历史名称，实际为点面平方残差的上中位数，不包含点点项。
 *
 * @param s 当前迭代状态；固定外参将主雷达系连接到 IMU 系。
 * @param obs 填充 valid_、HTH_、HTr_ 和残差统计，求解由 ESKF::Update() 完成。
 */
void LaserMapping::ObsModel(NavState &s, ESKF::CustomObservationModel &obs) {
    // 阶段 1：更新地图对应关系。
    ++observation_evaluations_;
    int cnt_pts = scan_down_lidar_->size();

    // LOG(INFO) << "obs from state: " << s.pos_.transpose() << ", " << s.rot_.unit_quaternion().coeffs().transpose();

    Timer::Evaluate(
        [&, this]() {
            // 当前迭代状态s给出IMU到世界的位姿，offset_*是Lidar到IMU的固定外参。
            // 因此 R_wl/t_wl 表示当前Lidar帧到世界系的变换。
            Mat3f R_wl = (s.rot_.matrix() * offset_R_lidar_fixed_).cast<float>();
            Vec3f t_wl = (s.rot_ * offset_t_lidar_fixed_ + s.pos_).cast<float>();

            // 只并行读 IVox 和按点写入独立槽位。离开并行区后仍按原点序压缩、归并并更新地图。
            const auto match_point = [&](std::int64_t raw_index) {
                const std::size_t i = static_cast<std::size_t>(raw_index);
                PointType &point_lidar = scan_down_lidar_->points[i];
                PointType &point_world = scan_down_world_->points[i];

                // 将点从当前帧Lidar坐标系变换到世界坐标系，用于在局部地图中查最近邻。
                Vec3f p_lidar = point_lidar.getVector3fMap();
                point_world.getVector3fMap() = R_wl * p_lidar + t_wl;
                point_world.intensity = point_lidar.intensity;

                auto &points_near = nearest_points_[i];
                points_near.clear();

                // 在IVox地图中搜索当前世界系点附近的地图点，后续用这些点拟合局部平面。
                ivox_->GetClosestPoint(point_world, points_near, fasterlio::NUM_MATCH_POINTS);
                point_selected_surf_[i] = points_near.size() >= fasterlio::MIN_NUM_MATCH_POINTS;

                // 点到点ICP复用同一批最近邻。只有能找到足够最近邻的点才有资格参与点到点约束。
                point_selected_icp_[i] = point_selected_surf_[i];

                // 最近邻数量足够时，尝试拟合局部平面，plane_coef_[i] = [nx, ny, nz, d]。
                if (point_selected_surf_[i]) {
                    point_selected_surf_[i] =
                        math::esti_plane(plane_coef_[i], points_near, fasterlio::ESTI_PLANE_THRESHOLD);
                }
                // 平面拟合和有效性验证
                if (point_selected_surf_[i]) {
                    auto temp = point_world.getVector4fMap();
                    temp[3] = 1.0;
                    float pd2 = plane_coef_[i].dot(temp);  // 计算点到平面的有符号距离。
                    // 根据点面残差和量测距离做经验筛选，剔除几何关系不可靠的匹配。
                    // 该条件等价于 FAST-LIO 中的 s = 1 - 0.9 * fabs(pd2) / sqrt(range), s > 0.9。
                    // 化简后得到 range > 81 * pd2^2，因此这里应使用 p_lidar.norm() 而不是 squaredNorm()。
                    // 含义是远处点允许稍大的点面残差，近处点需要更严格的平面一致性。
                    // 但是要踢掉点到面距离太离谱的匹配点
                    bool valid_corr = p_lidar.norm() > 81 * pd2 * pd2;
                    if (valid_corr) {
                        point_selected_surf_[i] = true;
                        residuals_[i] = pd2;
                    } else {
                        point_selected_surf_[i] = false;
                    }
                }
            };
            const bool dual = threading::DualCoreTracking();
            const int search_threads = dual ? threading::DualCoreLioMatchThreads() : lio_parallel_threads_;
            bool team_ok = true;
#pragma omp parallel num_threads(search_threads) reduction(&& : team_ok)
            {
                // OpenMP 可能在预热后更换线程。失败的工作线程不接触点云，退出并行区后重算。
                try {
                    threading::ApplyOnlineParallelWorkerPolicy();
                    team_ok = !dual || omp_get_num_threads() == search_threads;
                } catch (const std::exception&) {
                    team_ok = false;
                }
#pragma omp for schedule(static)
                for (std::int64_t i = 0; i < cnt_pts; ++i) {
                    if (team_ok) match_point(i);
                }
            }
            if (!team_ok) {
                LOG_FIRST_N(ERROR, 1) << "event=LOC_LIO_SERIAL_FALLBACK 并行搜索组异常，按原顺序重算近邻";
                for (std::int64_t i = 0; i < cnt_pts; ++i) match_point(i);
            }
        },
        "    ObsModel (Lidar Match)");

    // 阶段 2：压缩有效点并检查面约束数量。
    effect_feat_surf_ = 0;
    effect_feat_icp_ = 0;

    // 将并行阶段筛选出的有效点压缩到corr_pts_/corr_norm_前部，便于后面只遍历有效点。
    // corr_pts_前三维保存Lidar系点坐标，第4维保存点面有符号残差。
    corr_pts_.resize(cnt_pts);
    corr_lidar_ids_.resize(cnt_pts);
    corr_norm_.resize(cnt_pts);
    for (int i = 0; i < cnt_pts; i++) {
        if (point_selected_surf_[i]) {
            corr_norm_[effect_feat_surf_] = plane_coef_[i];
            corr_pts_[effect_feat_surf_] = scan_down_lidar_->points[i].getVector4fMap();
            corr_pts_[effect_feat_surf_][3] = residuals_[i];
            corr_lidar_ids_[effect_feat_surf_] = scan_down_lidar_->points[i].lidar_id;

            effect_feat_surf_++;
        }

        if (point_selected_icp_[i]) {
            effect_feat_icp_++;
        }
    }

    corr_pts_.resize(effect_feat_surf_);
    corr_lidar_ids_.resize(effect_feat_surf_);
    corr_norm_.resize(effect_feat_surf_);

    // 点面数量是整个观测的前置门槛；后面的可选点点项不能绕过它。
    // [lio-plane-count-gate]
    if (effect_feat_surf_ < 20) {
        obs.valid_ = false;
        LOG(WARNING) << "event=LIO_FEATURES_INSUFFICIENT 有效平面特征点不足 surface_points=" << effect_feat_surf_ << ", icp: " << effect_feat_icp_
                     << ", required: " << 20;
        return;
    }
    // [lio-plane-count-gate]

    // 阶段 3：累加点面观测信息。
    const Mat3f off_R = offset_R_lidar_fixed_.cast<float>();
    const Vec3f off_t = offset_t_lidar_fixed_.cast<float>();
    const Mat3f Rt = s.rot_.matrix().transpose().cast<float>();

    // 点面ICP部分：每个有效点贡献一个标量残差 r = - point_to_plane_distance。
    // 观测只约束6维位姿，因此最终累加到6x6的HTH_和6x1的HTr_。
    obs.HTH_.setZero();
    obs.HTr_.setZero();

    constexpr int kReductionBlockSize = 64;
    const int plane_blocks = (effect_feat_surf_ + kReductionBlockSize - 1) / kReductionBlockSize;
    observation_hessian_blocks_.resize(plane_blocks);
    observation_gradient_blocks_.resize(plane_blocks);
    observation_residual_squared_.resize(effect_feat_surf_);

#pragma omp parallel num_threads(lio_parallel_threads_)
    {
    threading::ApplyOnlineParallelWorkerPolicy();
#pragma omp for schedule(static)
    for (int block = 0; block < plane_blocks; ++block) {
        Mat6d hessian = Mat6d::Zero();
        Vec6d gradient = Vec6d::Zero();
        const int end = std::min(effect_feat_surf_, (block + 1) * kReductionBlockSize);
        for (int i = block * kReductionBlockSize; i < end; ++i) {
            // [lio-plane-jacobian]
            Vec3f point_this_be = corr_pts_[i].head<3>();      // 雷达坐标系下的点。
            Vec3f point_this = off_R * point_this_be + off_t;  // IMU 坐标系下的点。
            // 旋转扰动对点坐标的影响由叉乘矩阵表达，后面用于构造姿态雅可比。
            Mat3f point_crossmat = math::SKEW_SYM_MATRIX(point_this);

            // get the normal vector of closest surface/corner
            Vec3f norm_vec = corr_norm_[i].head<3>();

            // calculate the Measurement Jacobian matrix H
            // 残差是世界系点到世界系平面的距离。平移雅可比就是平面法向量；
            // 姿态雅可比需要把世界系法向量转回IMU切空间，再与Lidar点在IMU系下的位置叉乘。
            Vec3f C(Rt * norm_vec);
            Vec3f A(point_crossmat * C);

            Eigen::Matrix<double, 1, ESKF::pose_obs_dim_> J;
            J.setZero();
            J << norm_vec[0], norm_vec[1], norm_vec[2], A[0], A[1], A[2];

            // corr_pts_[i][3]里保存的是点到平面的有符号距离pd2。
            // 这里取负号，是为了让后续求解的dx沿着减小残差的方向更新。
            float res = -corr_pts_[i][3];
            // [lio-plane-jacobian]

            // double w = huber_weight(res);
            PointType weighted_point;
            weighted_point.x = point_this_be.x();
            weighted_point.y = point_this_be.y();
            weighted_point.z = point_this_be.z();
            weighted_point.lidar_id = corr_lidar_ids_[i];
            // [lio-plane-information]
            double w = PointInformationScale(weighted_point, norm_vec.cast<double>(), s);

            hessian.noalias() += ((J.transpose() * J).eval() * w) * options_.plane_icp_weight_;
            gradient.noalias() += (J.transpose() * res * w) * options_.plane_icp_weight_;
            observation_residual_squared_[i] = res * res;
            // [lio-plane-information]
        }
        observation_hessian_blocks_[block] = hessian;
        observation_gradient_blocks_[block] = gradient;
    }

    }
    // Fixed block order, including when OpenMP uses fewer workers than requested.
    for (int block = 0; block < plane_blocks; ++block) {
        obs.HTH_ += observation_hessian_blocks_[block];
        obs.HTr_ += observation_gradient_blocks_[block];
    }

    // 阶段 4：记录点面残差统计。
    // 此统计只含点面项；mean_ 沿用旧名称，实际存放平方残差的上中位数。
    // [lio-plane-residual-statistic]
    auto& res_sq = observation_residual_squared_;
    if (!res_sq.empty()) {
        obs.lidar_residual_max_ = *std::max_element(res_sq.begin(), res_sq.end());
        auto median = res_sq.begin() + res_sq.size() / 2;
        std::nth_element(res_sq.begin(), median, res_sq.end());
        obs.lidar_residual_mean_ = *median;
        // LOG(INFO) << "residual mean: " << obs.lidar_residual_mean_ << ", max: " << obs.lidar_residual_max_
        //           << ", 85%: " << res_sq[res_sq.size() * 0.85];
    }
    // [lio-plane-residual-statistic]

    // 阶段 5：按配置叠加点点观测。
    // 点到点ICP部分

    if (options_.enable_icp_part_) {
        // 点到点ICP为每个有效点贡献3维残差：当前点世界坐标 - 最近地图点世界坐标。
        // 它是点面约束的补充，权重由options_.icp_weight_控制。
        const int icp_blocks = (cnt_pts + kReductionBlockSize - 1) / kReductionBlockSize;
        observation_hessian_blocks_.resize(icp_blocks);
        observation_gradient_blocks_.resize(icp_blocks);
        const Mat3d rotation = s.rot_.matrix() * offset_R_lidar_fixed_;

#pragma omp parallel num_threads(lio_parallel_threads_)
        {
        threading::ApplyOnlineParallelWorkerPolicy();
#pragma omp for schedule(static)
        for (int block = 0; block < icp_blocks; ++block) {
            Mat6d hessian = Mat6d::Zero();
            Vec6d gradient = Vec6d::Zero();
            const int end = std::min(cnt_pts, (block + 1) * kReductionBlockSize);
            for (int i = block * kReductionBlockSize; i < end; ++i) {
                if (point_selected_icp_[i] == false) {
                    continue;
                }

                // q是当前点在Lidar系下的坐标，qs是使用当前状态投影后的世界系坐标。
                Vec3d q = scan_down_lidar_->points[i].getVector3fMap().cast<double>();
                Vec3d qs = scan_down_world_->points[i].getVector3fMap().cast<double>();

                Eigen::Matrix<double, 3, ESKF::pose_obs_dim_> J;
                J.setZero();

                // 平移部分
                J.block<3, 3>(0, 0) = Mat3d::Identity();

                // 旋转部分
                J.block<3, 3>(0, 3) = -rotation * SO3::hat(q);

                // 点到点残差：当前点世界坐标和最近地图点世界坐标之差。
                Vec3d e = qs - nearest_points_[i][0].getVector3fMap().cast<double>();

                // 过大的点到点残差通常对应错误最近邻，直接剔除。
                if (e.norm() > 0.5) {
                    point_selected_icp_[i] = false;
                    continue;
                }

                hessian.noalias() += (J.transpose() * J) * options_.icp_weight_;
                gradient.noalias() += (-J.transpose() * e) * options_.icp_weight_;
            }
            observation_hessian_blocks_[block] = hessian;
            observation_gradient_blocks_[block] = gradient;
        }

        }
        // 将点到点ICP的信息量累加到同一个6维位姿观测中。
        for (int block = 0; block < icp_blocks; ++block) {
            obs.HTH_ += observation_hessian_blocks_[block];
            obs.HTr_ += observation_gradient_blocks_[block];
        }
    }
}


CloudPtr LaserMapping::PrepareMapExportCloud(const CloudPtr& cloud) const {
    if (!cloud || !map_export_self_point_filter_config_.enabled) return cloud;
    CloudPtr filtered(new PointCloudType(*cloud));
    FilterSelfPoints(*filtered, map_export_self_point_filter_config_,
                     GetInitialLidarRotation().matrix());
    return filtered;
}

CloudPtr LaserMapping::GetGlobalMap(bool use_lio_pose, bool use_voxel, float res,
                                    bool apply_map_export_filter) {
    // 阶段 1：准备体素滤波器与雷达到 IMU 的固定变换。
    CloudPtr global_map(new PointCloudType);
    std::size_t map_export_removed = 0;

    // 体素滤波器在关键帧级和全局地图级复用，分辨率由调用方指定。
    pcl::VoxelGrid<PointType> voxel;
    voxel.setLeafSize(res, res, res);

    // 关键帧点云保存在Lidar坐标系下，拼接前需要先变换到IMU坐标系。
    SE3 T_imu_lidar(Eigen::Quaterniond(offset_R_lidar_fixed_).normalized(), offset_t_lidar_fixed_);

    // 阶段 2：逐关键帧执行可选自车过滤和体素降采样。
    for (auto &kf : all_keyframes_) {
        const CloudPtr source_cloud = kf->GetCloud();
        CloudPtr cloud = apply_map_export_filter
                             ? PrepareMapExportCloud(source_cloud)
                             : source_cloud;
        if (!cloud || cloud->empty()) continue;
        if (apply_map_export_filter && source_cloud) {
            map_export_removed += source_cloud->size() - cloud->size();
        }

        CloudPtr cloud_filter(new PointCloudType);

        // 可选地先对单个关键帧点云降采样，降低全局拼接的点数和内存占用。
        if (use_voxel) {
            if (multi_lidar_config_.enabled) {
                cloud_filter = DownsamplePreservingSource(cloud, res);
            } else {
                voxel.setInputCloud(cloud);
                voxel.filter(*cloud_filter);
            }

        } else {
            cloud_filter = cloud;
        }
        if (!cloud_filter || cloud_filter->empty()) continue;

        CloudPtr cloud_trans(new PointCloudType);

        // 保存调试地图时可使用原始LIO位姿；保存最终地图时通常使用回环优化后的位姿。
        // 阶段 3：按选定位姿变换到世界系并拼接。
        if (use_lio_pose) {
            pcl::transformPointCloud(*cloud_filter, *cloud_trans, (kf->GetLIOPose() * T_imu_lidar).matrix());
        } else {
            pcl::transformPointCloud(*cloud_filter, *cloud_trans, (kf->GetOptPose() * T_imu_lidar).matrix());
        }

        // 将当前关键帧点云累加到世界坐标系下的全局点云。
        *global_map += *cloud_trans;

        LOG(INFO) << "event=LIO_KEYFRAME_POSE 关键帧 id=" << kf->GetID() << ", pose: " << kf->GetOptPose().translation().transpose();
    }

    // 阶段 4：可选全局降采样并设置输出元数据。
    CloudPtr global_map_filtered(new PointCloudType);
    // 拼接完成后再做一次全局体素滤波，合并关键帧重叠区域中的冗余点。
    if (use_voxel) {
        if (multi_lidar_config_.enabled) {
            global_map_filtered = DownsamplePreservingSource(global_map, res);
        } else {
            voxel.setInputCloud(global_map);
            voxel.filter(*global_map_filtered);
        }
    } else {
        global_map_filtered = global_map;
    }

    // 补齐PCL保存PCD时需要的点云组织信息。
    global_map_filtered->is_dense = false;
    global_map_filtered->height = 1;
    global_map_filtered->width = global_map_filtered->size();

    LOG(INFO) << "event=LIO_GLOBAL_MAP 全局地图 points=" << global_map_filtered->size();
    if (apply_map_export_filter && map_export_self_point_filter_config_.enabled) {
        LOG(INFO) << "event=LIO_MAP_FILTERED 地图导出已移除车身点 points="
                  << map_export_removed << " 个关键帧点";
    }

    return global_map_filtered;
}

void LaserMapping::SaveMap() {
    // 保存地图
    auto global_map = GetGlobalMap(true);

    pcd_io::SaveWorldCloudBinaryCompressed("./data/lio.pcd", *global_map);

    LOG(INFO) << "event=LIO_MAP_SAVED LIO 地图已保存 path=./data/lio.pcd";
}

CloudPtr LaserMapping::GetRecentCloud() {
    if (lidar_buffer_.empty()) {
        return nullptr;
    }

    return lidar_buffer_.front();
}

CloudPtr LaserMapping::GetProjCloud() {
    if (!options_.proj_kfs_) return scan_undistort_;
    CloudPtr cloud(new PointCloudType(*scan_undistort_));
    ProjectKFs(cloud);
    return cloud;
}

}  // namespace lightning
