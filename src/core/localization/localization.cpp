#include <pcl/common/transforms.h>
#include <pcl_conversions/pcl_conversions.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iterator>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "common/debug_event.h"
#include "core/localization/lidar_loc/lidar_loc.h"
#include "core/localization/localization.h"

#include <opencv2/highgui.hpp>

#include "core/localization/pose_graph/pgo.h"
#include "io/yaml_io.h"
#include "ui/pangolin_window.h"
#include "utils/causal_trace.h"
#include "utils/thread_scheduling.h"

namespace lightning::loc {

namespace {
// 保持既有 LIO 帧时间换算，入队、处理水位和因果追踪都使用同一帧标识。
std::uint64_t LidarFrameStamp(const sensor_msgs::msg::PointCloud2& cloud) {
    return cloud.header.stamp.sec * 1e9 + cloud.header.stamp.nanosec;
}
}  // namespace

// ！ 构造函数
Localization::Localization(Options options) { options_ = options; }

// ！初始化函数
bool Localization::Init(const std::string& yaml_path, const std::string& global_map_path) {
    // 阶段 1：结束旧队列并重置门控。
    std::unique_lock<std::shared_mutex> lock(lifecycle_mutex_);
    if (lidar_loc_ != nullptr) {
        // 若已经启动，则变为初始化
        // Finish() joins the sensor worker, which may itself be waiting for
        // lifecycle access. Do not hold that lock while waiting for the worker.
        lock.unlock();
        Finish();
        lock.lock();
    }
    live_output_timestamp_gate_.Reset();
    last_imu_time_ = 0.0;

    // 阶段 2：装配 LIO 与地图定位。
    YAML_IO yaml(yaml_path);
    options_.with_ui_ = yaml.GetValue<bool>("system", "with_ui");

    /// lidar odom前端
    LaserMapping::Options opt_lio;
    opt_lio.is_in_slam_mode_ = false;

    lio_ = std::make_shared<LaserMapping>(opt_lio);
    if (!lio_->Init(yaml_path)) {
        LOG(ERROR) << "event=LIO_INIT_FAILED LIO 初始化失败";
        return false;
    }

    /// 激光定位
    LidarLoc::Options lidar_loc_options;
    lidar_loc_options.runtime_dtc = options_.runtime_dtc;
    lidar_loc_options.update_dynamic_cloud_ = yaml.GetValue<bool>("lidar_loc", "update_dynamic_cloud");
    lidar_loc_options.force_2d_ = yaml.GetValue<bool>("lidar_loc", "force_2d");
    lidar_loc_options.map_option_.enable_dynamic_polygon_ = false;
    lidar_loc_options.map_option_.map_path_ = global_map_path;
    lidar_loc_ = std::make_shared<LidarLoc>(lidar_loc_options);

    if (options_.with_ui_) {
        ui_ = std::make_shared<ui::PangolinWindow>();
        ui_->SetCurrentScanSize(1);
        if (ui_->Init()) {
            lidar_loc_->SetUI(ui_);
        } else {
            LOG(ERROR) << "event=LOC_UI_INIT_FAILED 三维界面初始化失败，继续无界面运行";
            ui_.reset();
            options_.with_ui_ = false;
        }

        // lio_->SetUI(ui_);
    }

    if (!lidar_loc_->Init(yaml_path)) {
        LOG(ERROR) << "event=LOC_INIT_FAILED 激光定位初始化失败";
        return false;
    }

    // 阶段 3：配置 PGO。
    /// pose graph
    pgo_ = std::make_shared<PGO>();
    pgo_->SetDebug(false);
    const YAML::Node localization_pgo = YAML::LoadFile(yaml_path)["localization_pgo"];
    pgo_->SetDrSmoothingEnabled(localization_pgo
                                    ? localization_pgo["enable_dr_smoothing"].as<bool>(true)
                                    : true);
    pgo_->SetDrExtrapolationEnabled(localization_pgo
                                        ? localization_pgo["enable_dr_extrapolation"].as<bool>(true)
                                        : true);
    const double covariance_position_noise = localization_pgo
        ? localization_pgo["covariance_position_noise_m_sqrt_sec"].as<double>(0.2) : 0.2;
    const double covariance_angle_noise = localization_pgo
        ? localization_pgo["covariance_angle_noise_deg_sqrt_sec"].as<double>(2.0) : 2.0;
    if (!std::isfinite(covariance_position_noise) || covariance_position_noise <= 0 ||
        !std::isfinite(covariance_angle_noise) || covariance_angle_noise <= 0) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID PGO 协方差过程噪声无效"; return false;
    }
    pgo_->SetCovarianceProcessNoise(covariance_position_noise, covariance_angle_noise * M_PI / 180.0);

    // 阶段 4：配置并启动输入队列。
    const YAML::Node system = YAML::LoadFile(yaml_path)["system"];
    options_.enable_lidar_loc_skip_ =
        system && system["enable_lidar_loc_skip"] ? system["enable_lidar_loc_skip"].as<bool>() : false;
    options_.enable_lidar_loc_rviz_ =
        system && system["enable_lidar_loc_rviz"] ? system["enable_lidar_loc_rviz"].as<bool>() : false;
    options_.lidar_loc_skip_num_ =
        system && system["lidar_loc_skip_num"] ? system["lidar_loc_skip_num"].as<int>() : 1;
    options_.enable_lidar_odom_skip_ =
        system && system["enable_lidar_odom_skip"] ? system["enable_lidar_odom_skip"].as<bool>() : false;
    options_.lidar_odom_skip_num_ =
        system && system["lidar_odom_skip_num"] ? system["lidar_odom_skip_num"].as<int>() : 1;
    // 跳帧计数与 Livox 共用，启用时保持原先的预处理后计数、入队前筛选顺序。
    defer_pointcloud_preprocess_ = options_.online_mode_ && threading::DualCoreTracking() &&
                                   !options_.enable_lidar_odom_skip_;
    lidar_preprocess_failures_ = 0;
    options_.loc_on_kf_ = yaml.GetValue<bool>("lidar_loc", "loc_on_kf");
    imu_static_hold_enabled_ =
        system && system["enable_imu_static_hold"]
            ? system["enable_imu_static_hold"].as<bool>()
            : false;
    {
        std::lock_guard<std::mutex> static_lock(static_detector_mutex_);
        static_imu_window_.clear();
        static_gyro_sum_ = 0.0;
        static_gyro_sq_sum_ = 0.0;
        static_gyro_vector_sum_.setZero();
        static_accel_sum_ = 0.0;
        static_accel_sq_sum_ = 0.0;
        last_static_lio_stamp_ = 0.0;
        last_static_lio_speed_ = 0.0;
        last_static_lio_reliable_ = false;
        static_lio_poses_.clear();
        static_gyro_bias_.setZero();
        static_bias_stable_updates_ = 0;
        static_lio_unreliable_updates_ = 0;
        static_lio_motion_updates_ = 0;
        static_candidate_since_ = static_candidate_lio_stamp_ = 0.0;
        static_cooldown_until_ = 0.0;
        static_hold_lio_anchor_ = SE3();
        static_guard_rotation_ = static_guard_translation_ = 0.0;
        static_reset_requested_ = false;
        last_valid_lidar_loc_stamp_ = 0.0;
        static_wheel_speed_history_.clear();
        last_wheel_speed_stamp_ = 0.0;
        wheel_speed_observed_ = false;
        wheel_timestamp_mismatch_reported_ = false;
        static_exit_count_ = 0;
        imu_static_hold_active_ = false;
    }

    const size_t sensor_queue_size =
        system && system["online_sensor_queue_size"]
            ? system["online_sensor_queue_size"].as<size_t>()
            : 10000;
    if (sensor_queue_size == 0) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID system.online_sensor_queue_size 必须为正数";
        return false;
    }
    sensor_proc_.SetMaxSize(sensor_queue_size);
    online_sensor_max_lag_sec_ =
        system && system["online_sensor_max_lag_sec"]
            ? system["online_sensor_max_lag_sec"].as<double>()
            : 0.0;
    online_sensor_resume_lag_sec_ =
        system && system["online_sensor_resume_lag_sec"]
            ? system["online_sensor_resume_lag_sec"].as<double>()
            : online_sensor_max_lag_sec_ * 0.5;
    if (online_sensor_max_lag_sec_ < 0.0 || online_sensor_resume_lag_sec_ < 0.0 ||
        (online_sensor_max_lag_sec_ > 0.0 &&
         online_sensor_resume_lag_sec_ >= online_sensor_max_lag_sec_)) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID 在线传感器延迟阈值必须满足 0 <= resume < max";
        return false;
    }
    lidar_overload_throttled_ = false;
    LOG(INFO) << "event=LOC_SENSOR_QUEUE_CONFIG 在线传感器队列配置 size=" << sensor_queue_size
              << ", lidar overload max_lag_sec=" << online_sensor_max_lag_sec_
              << ", resume_lag_sec=" << online_sensor_resume_lag_sec_;
    // Online localization must operate on the freshest projected scan. A
    // backlog is harmful here: global relocalization can be expensive, and
    // replaying stale scans afterwards prevents timely confirmation.
    // [localization-map-queue-limit]
    const size_t default_loc_queue_size = 1;
    const size_t loc_queue_size =
        system && system["online_lidar_loc_queue_size"]
            ? system["online_lidar_loc_queue_size"].as<size_t>()
            : default_loc_queue_size;
    if (loc_queue_size == 0) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID system.online_lidar_loc_queue_size 必须为正数";
        return false;
    }
    lidar_loc_proc_cloud_.SetMaxSize(loc_queue_size);
    // [localization-map-queue-limit]

    sensor_proc_.SetName("传感器顺序队列");
    lidar_loc_proc_cloud_.SetName("激光定位");
    high_frequency_output_proc_.SetName("高频定位输出");
    high_frequency_output_proc_.SetMaxSize(1);
    high_frequency_output_proc_.SetLatestInterval(options_.output_min_interval_);
    sensor_proc_.SetThreadInit([] {
        threading::ConfigureSensorThread();
    });
    high_frequency_output_proc_.SetThreadInit([] {
        threading::ApplyOnlineThreadRole(threading::OnlineThreadRole::kOutput, "loc_output");
    });
    lidar_loc_proc_cloud_.SetThreadInit([] {
        threading::ConfigureMatchThread();
    });

    // 允许跳帧
    lidar_loc_proc_cloud_.SetSkipParam(options_.enable_lidar_loc_skip_, options_.lidar_loc_skip_num_);

    // [localization-init-dispatch]
    sensor_proc_.SetProcFunc([this](const SensorInput& input) { ProcessSensorInput(input); });
    lidar_loc_proc_cloud_.SetProcFunc([this](const LidarLocInput& input) { LidarLocProcCloud(input); });
    // [localization-init-dispatch]

    if (options_.online_mode_) {
        {
            std::lock_guard<std::mutex> arrival_lock(arrival_mutex_);
            primary_arrivals_.clear();
        }
        sensor_proc_.Start();
        lidar_loc_proc_cloud_.Start();
    }

    // 阶段 5：连接全局与实时输出。
    // 下面先定义回调；回调被调用时才持锁执行时间门控、更新状态与向上交付。
    auto publish_localization_result = [this](const LocalizationResult& res) {
        std::lock_guard<std::mutex> dispatch_lock(live_output_dispatch_mutex_);
        const auto timestamp_decision = live_output_timestamp_gate_.Observe(res.timestamp_);
        if (!timestamp_decision.accepted) {
            std::ostringstream message;
            message << "event=LOC_LIVE_TIMESTAMP_ROLLBACK 丢弃时间戳非递增的实时定位输出 timestamp="
                    << std::setprecision(16) << res.timestamp_
                    << ", last_accepted=" << timestamp_decision.reference_timestamp
                    << ", rollback_sec=" << timestamp_decision.lag_sec;
            LOG(WARNING) << message.str();
            debug_event::EmitThrottled("live_output_timestamp_rollback", message.str(),
                                       std::chrono::seconds(1));
            return;
        }
        // if (loc_result_.timestamp_ > 0) {
        //             double loc_fps = 1.0 / (res.timestamp_ - loc_result_.timestamp_);
        //             // LOG_EVERY_N(INFO, 10) << "loc fps: " << loc_fps;
        //         }

        loc_result_ = res;

        if (tf_callback_ && loc_result_.valid_) {
            tf_callback_(loc_result_.ToGeoMsg());
        }

        if (ui_) {
            ui_->UpdateNavState(loc_result_.ToNavState());
            ui_->UpdateRecentPose(loc_result_.pose_);
        }

        if (localization_result_callback_) {
            localization_result_callback_(loc_result_);
        }
    };
    // Global optimization output can arrive behind the current extrapolated
    // timestamp. Keep it on a separate evaluation path so live ROS output
    // never rolls time backwards.
    pgo_->SetGlobalOutputHandleFunction([this](const LocalizationResult& res) {
        if (global_localization_result_callback_) global_localization_result_callback_(res);
    });
    high_frequency_output_proc_.SetProcFunc(publish_localization_result);
    pgo_->SetHighFrequencyGlobalOutputHandleFunction(
        [this, publish_localization_result](const LocalizationResult& result) {
            if (options_.online_mode_) {
                high_frequency_output_proc_.AddMessage(result);
            } else {
                publish_localization_result(result);
            }
        });
    if (options_.online_mode_) high_frequency_output_proc_.Start();

    // 阶段 6：完成点云预处理配置。
    ConfigurePointCloudPreprocessor(yaml);
    return true;
}

void Localization::ConfigurePointCloudPreprocessor(const YAML_IO& yaml) {
    preprocess_.reset(new PointCloudPreprocess());
    preprocess_->Blind() = yaml.GetValue<double>("fasterlio", "blind");
    preprocess_->TimeScale() = yaml.GetValue<double>("fasterlio", "time_scale");
    // 此入口先转为 CloudPtr，再交给 LIO，不会经过 LIO 自己的 PointCloud2 预处理器。
    preprocess_->LivoxPointTimeScale() = lio_->GetLivoxPointTimeScale();
    int lidar_type = yaml.GetValue<int>("fasterlio", "lidar_type");
    preprocess_->NumScans() = yaml.GetValue<int>("fasterlio", "scan_line");
    preprocess_->PointFilterNum() = yaml.GetValue<int>("fasterlio", "point_filter_num");
    float height_max = yaml.GetValue<float>("roi", "height_max");
    float height_min = yaml.GetValue<float>("roi", "height_min");

    preprocess_->SetHeightROI(height_max, height_min);

    LOG(INFO) << "event=LIDAR_TYPE 雷达类型 lidar_type=" << lidar_type;
    if (lidar_type == 1) {
        preprocess_->SetLidarType(LidarType::AVIA);
        LOG(INFO) << "event=LIDAR_TYPE 使用 AVIA 雷达，定位入口点时间戳比例 loc_livox_point_time_scale="
                  << preprocess_->LivoxPointTimeScale();
    } else if (lidar_type == 2) {
        preprocess_->SetLidarType(LidarType::VELO32);
        LOG(INFO) << "event=LIDAR_TYPE 使用 Velodyne 32 线雷达";
    } else if (lidar_type == 3) {
        preprocess_->SetLidarType(LidarType::OUST64);
        LOG(INFO) << "event=LIDAR_TYPE 使用 OUST 64 线雷达";
    } else if (lidar_type == 4) {
        preprocess_->SetLidarType(LidarType::ROBOSENSE);
        LOG(INFO) << "event=LIDAR_TYPE 使用 OUST 64 线雷达";
    } else {
        LOG(WARNING) << "event=LIDAR_TYPE_UNKNOWN 未知的 lidar_type";
    }
}

void Localization::ProcessLidarMsg(const sensor_msgs::msg::PointCloud2::SharedPtr cloud) {
    std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    const int lidar_id = lio_ && lio_->IsMultiLidarEnabled() ? lio_->GetMultiLidarConfig().primary_lidar_id : 0;
    lifecycle_lock.unlock();
    ProcessLidarMsg(cloud, lidar_id);
}

void Localization::ProcessLidarMsg(const sensor_msgs::msg::PointCloud2::SharedPtr cloud, int lidar_id) {
    HandlePointCloud2(cloud, lidar_id, false);
}

void Localization::HandlePointCloud2(const sensor_msgs::msg::PointCloud2::SharedPtr& cloud, int lidar_id,
                                     bool from_sensor_queue) {
    if (!cloud) return;
    const auto received_at = std::chrono::steady_clock::now();
    const bool profiling_enabled = profiling::ComputeProfilingEnabled();
    profiling::Stopwatch outer_profile_timer(profiling_enabled);
    std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    const double timestamp = static_cast<double>(cloud->header.stamp.sec) +
                             static_cast<double>(cloud->header.stamp.nanosec) * 1e-9;
    if (!from_sensor_queue && ShouldThrottleLidarInput(timestamp)) return;
    if (preprocess_ == nullptr || lidar_loc_ == nullptr || lio_ == nullptr || pgo_ == nullptr) {
        return;
    }

    if (!from_sensor_queue) {
        RememberPrimaryArrival(lidar_id, static_cast<std::uint64_t>(cloud->header.stamp.sec) * 1000000000ULL +
                                   cloud->header.stamp.nanosec, received_at);
        if (defer_pointcloud_preprocess_) {
            // 回调不等待预处理锁。原始点云与 IMU 一起受原有队列容量和淘汰策略约束。
            ObserveSensorEnqueued(static_cast<double>(LidarFrameStamp(*cloud)) * 1e-9);
            sensor_proc_.AddMessage({nullptr, nullptr, lidar_id, false,
                                     profiling_enabled ? std::chrono::steady_clock::now()
                                                       : std::chrono::steady_clock::time_point{}, cloud});
            return;
        }
    }

    UL input_lock(input_mutex_);
    CloudPtr laser_cloud(new PointCloudType);
    profiling::Stopwatch preprocess_profile_timer(profiling_enabled);
    try {
        preprocess_->Process(cloud, laser_cloud);
    } catch (const std::runtime_error& error) {
        if (!from_sensor_queue) throw;
        // 缺少必要字段时 ROS 点云迭代器会抛异常，避免一帧异常终止整个传感器线程。
        // 此时队列已交付消息，单独记录转换错误，避免将一次输入同时计为已处理和队列丢弃。
        if (++lidar_preprocess_failures_ == 1 || lidar_preprocess_failures_ % 100 == 0) {
            LOG(ERROR) << "event=LOC_LIDAR_PREPROCESS_FAILED 丢弃预处理失败的雷达帧 lidar_id="
                       << lidar_id << " timestamp=" << std::setprecision(16) << timestamp
                       << " failures_total=" << lidar_preprocess_failures_ << " detail=" << error.what();
        }
        return;
    }
    const profiling::TimingSample preprocess_timing = preprocess_profile_timer.Stop();
    laser_cloud->header.stamp = LidarFrameStamp(*cloud);

    // 应用里程计跳帧策略。
    bool process_lidar_odom = true;
    if (options_.enable_lidar_odom_skip_) {
        const int skip_num = options_.lidar_odom_skip_num_ > 0 ? options_.lidar_odom_skip_num_ : 1;
        process_lidar_odom = lidar_odom_skip_cnt_ == 0;
        lidar_odom_skip_cnt_ = (lidar_odom_skip_cnt_ + 1) % skip_num;
    }
    if (!process_lidar_odom) return;
    // 已在消费线程时直接调用 LIO，二次入队会使后续 IMU 越过当前点云。
    profiling::Stopwatch dispatch_profile_timer(profiling_enabled);
    // [localization-lidar-enqueue]
    if (options_.online_mode_ && !from_sensor_queue) {
        ObserveSensorEnqueued(static_cast<double>(laser_cloud->header.stamp) * 1e-9);
        sensor_proc_.AddMessage({nullptr, laser_cloud, lidar_id, false,
                                profiling_enabled ? std::chrono::steady_clock::now()
                                                  : std::chrono::steady_clock::time_point{}});
        // [localization-lidar-enqueue]
        input_lock.unlock();
        lifecycle_lock.unlock();
    } else {
        input_lock.unlock();
        lifecycle_lock.unlock();
        LidarOdomProcCloud(laser_cloud, lidar_id);
    }
    const profiling::TimingSample dispatch_timing = dispatch_profile_timer.Stop();
    const profiling::TimingSample outer_timing = outer_profile_timer.Stop();
    if (profiling_enabled) {
        const auto summary =
            lidar_input_timing_window_.Add({preprocess_timing, dispatch_timing, outer_timing});
        if (summary) {
            LOG(INFO) << "COMPUTE_BENCH_SUMMARY module=lidar_input source=pointcloud2"
                      << " timestamp_s=" << timestamp << " lidar_id=" << lidar_id
                      << " from_sensor_queue=" << from_sensor_queue
                      << " last_output_points=" << laser_cloud->size()
                      << ' ' << profiling::FormatTimingWindow(*summary)
                      << " sensor_queue_pending=" << sensor_proc_.PendingCount()
                      << " sensor_queue_dropped_total=" << sensor_proc_.DroppedCount();
        }
    }
}

void Localization::ProcessLivoxLidarMsg(const livox_ros_driver2::msg::CustomMsg::SharedPtr cloud) {
    // 阶段 1：检查模块并串行进入输入处理。
    const auto received_at = std::chrono::steady_clock::now();
    const bool profiling_enabled = profiling::ComputeProfilingEnabled();
    profiling::Stopwatch outer_profile_timer(profiling_enabled);
    std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    const double timestamp = cloud
                                 ? static_cast<double>(cloud->header.stamp.sec) +
                                       static_cast<double>(cloud->header.stamp.nanosec) * 1e-9
                                 : 0.0;
    if (ShouldThrottleLidarInput(timestamp)) return;
    UL input_lock(input_mutex_);
    if (preprocess_ == nullptr || lidar_loc_ == nullptr || lio_ == nullptr || pgo_ == nullptr) {
        return;
    }

    // 阶段 2：预处理并确定雷达身份。
    // 串行模式
    CloudPtr laser_cloud(new PointCloudType);
    profiling::Stopwatch preprocess_profile_timer(profiling_enabled);
    preprocess_->Process(cloud, laser_cloud);
    const profiling::TimingSample preprocess_timing = preprocess_profile_timer.Stop();
    laser_cloud->header.stamp = cloud->header.stamp.sec * 1e9 + cloud->header.stamp.nanosec;

    const int lidar_id = lio_->IsMultiLidarEnabled() ? lio_->GetMultiLidarConfig().primary_lidar_id : 0;
    RememberPrimaryArrival(lidar_id, laser_cloud->header.stamp, received_at);
    // 阶段 3：应用里程计跳帧策略。
    bool process_lidar_odom = true;
    if (options_.enable_lidar_odom_skip_) {
        const int skip_num = options_.lidar_odom_skip_num_ > 0 ? options_.lidar_odom_skip_num_ : 1;
        process_lidar_odom = lidar_odom_skip_cnt_ == 0;
        lidar_odom_skip_cnt_ = (lidar_odom_skip_cnt_ + 1) % skip_num;
    }
    if (!process_lidar_odom) return;
    // 阶段 4：分派点云并记录耗时。
    profiling::Stopwatch dispatch_profile_timer(profiling_enabled);
    if (options_.online_mode_) {
        ObserveSensorEnqueued(static_cast<double>(laser_cloud->header.stamp) * 1e-9);
        sensor_proc_.AddMessage({nullptr, laser_cloud, lidar_id, false,
                                profiling_enabled ? std::chrono::steady_clock::now()
                                                  : std::chrono::steady_clock::time_point{}});
        input_lock.unlock();
        lifecycle_lock.unlock();
    } else {
        input_lock.unlock();
        lifecycle_lock.unlock();
        LidarOdomProcCloud(laser_cloud, lidar_id);
    }
    const profiling::TimingSample dispatch_timing = dispatch_profile_timer.Stop();
    const profiling::TimingSample outer_timing = outer_profile_timer.Stop();
    if (profiling_enabled) {
        const auto summary =
            lidar_input_timing_window_.Add({preprocess_timing, dispatch_timing, outer_timing});
        if (summary) {
            LOG(INFO) << "COMPUTE_BENCH_SUMMARY module=lidar_input source=livox_custom"
                      << " timestamp_s=" << timestamp << " lidar_id=" << lidar_id
                      << " last_output_points=" << laser_cloud->size()
                      << ' ' << profiling::FormatTimingWindow(*summary)
                      << " sensor_queue_pending=" << sensor_proc_.PendingCount()
                      << " sensor_queue_dropped_total=" << sensor_proc_.DroppedCount();
        }
    }
}

void Localization::RememberPrimaryArrival(int lidar_id, std::uint64_t stamp,
                                         std::chrono::steady_clock::time_point received_at) {
    const int primary = lio_->IsMultiLidarEnabled() ? lio_->GetMultiLidarConfig().primary_lidar_id : 0;
    if (lidar_id != primary) return;
    std::lock_guard<std::mutex> lock(arrival_mutex_);
    // Keep the first arrival for duplicate timestamps. At 10 Hz the bound
    // covers 25.6 seconds; drops never turn this into an unbounded ledger.
    primary_arrivals_.emplace(stamp, received_at);
    while (primary_arrivals_.size() > 256) primary_arrivals_.erase(primary_arrivals_.begin());
}

void Localization::ProcessSensorInput(const SensorInput& input) {
    // 阶段 1：记录队列等待。
    const bool trace = profiling::CausalTraceEnabled();
    profiling::Stopwatch trace_timer(trace);
    const double trace_queue_ms = trace && input.enqueued_at != std::chrono::steady_clock::time_point{}
        ? std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - input.enqueued_at).count()
        : -1.0;
    if (profiling::ComputeProfilingEnabled() &&
        input.enqueued_at != std::chrono::steady_clock::time_point{}) {
        const auto dequeued_at = std::chrono::steady_clock::now();
        profiling::TimingSample age;
        age.valid = true;
        age.wall_ms = std::chrono::duration<double, std::milli>(dequeued_at - input.enqueued_at).count();
        auto& window = input.is_imu ? imu_queue_timing_window_ : lidar_queue_timing_window_;
        if (const auto summary = window.Add({age}, dequeued_at)) {
            const auto& wall = summary->stages.front().wall_ms;
            LOG(INFO) << std::fixed << std::setprecision(6)
                      << "COMPUTE_BENCH_SUMMARY module=sensor_queue source="
                      << (input.is_imu ? "imu" : "lidar")
                      << " window_s=" << summary->window_s << " samples=" << wall.count
                      << " queue_wait_mean_ms=" << wall.mean
                      << " queue_wait_p95_ms=" << wall.p95
                      << " queue_wait_p99_ms=" << wall.p99
                      << " queue_wait_max_ms=" << wall.max;
        }
    }
    // 阶段 2：分派 IMU 或点云。
    const auto frame_stamp = input.raw_cloud ? LidarFrameStamp(*input.raw_cloud)
                                             : (input.cloud ? input.cloud->header.stamp : 0);
    const double timestamp = input.is_imu && input.imu ? input.imu->timestamp
                                                       : static_cast<double>(frame_stamp) * 1e-9;
    // [localization-sensor-dispatch]
    if (input.is_imu) {
        ProcessIMUData(input.imu);
    } else if (input.raw_cloud) {
        HandlePointCloud2(input.raw_cloud, input.lidar_id, true);
    } else {
        LidarOdomProcCloud(input.cloud, input.lidar_id);
    }
    // [localization-sensor-dispatch]
    // 阶段 3：推进完成进度。
    // This frontier means callback completion, not merely dequeue/start.
    ObserveSensorProcessed(timestamp);
    if (trace) {
        const auto elapsed = trace_timer.Stop();
        // Normal IMU callbacks need no detailed trace; retain every lidar and
        // slow IMU callback, without altering existing all-message summaries.
        if (!input.is_imu || trace_queue_ms >= 5.0 || elapsed.wall_ms >= 20.0) {
            profiling::CausalEvent event;
            event.kind = "sensor_process"; event.source = input.is_imu ? "imu" : "lidar";
            event.stamp = timestamp;
            event.frame_id = frame_stamp;
            event.duration_ms = elapsed.wall_ms; event.thread_cpu_ms = elapsed.thread_cpu_ms;
            event.queue_wait_ms = trace_queue_ms;
            profiling::RecordCausalEvent(event);
        }
    }
}

void Localization::LidarOdomProcCloud(CloudPtr cloud, int lidar_id) {
    // LIO must observe IMU and lidar in callback order. Running this update in
    // a second worker lets later IMU callbacks overtake the cloud and changes
    // the filter result relative to offline processing.
    const auto wait_started = profiling::CausalTraceEnabled() ? std::chrono::steady_clock::now()
                                                            : std::chrono::steady_clock::time_point{};
    const double trace_stamp = cloud ? cloud->header.stamp * 1e-9 : 0.0;
    std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    profiling::TraceLockWait("lidar_lifecycle", trace_stamp, wait_started);
    const auto processing_started = wait_started == std::chrono::steady_clock::time_point{}
        ? wait_started : std::chrono::steady_clock::now();
    UL processing_lock(processing_mutex_);
    profiling::TraceLockWait("lidar_processing", trace_stamp, processing_started);

    if (lio_ == nullptr) {
        return;
    }
    double latest_input_stamp = 0.0;
    {
        std::lock_guard<std::mutex> stats_lock(runtime_stats_mutex_);
        latest_input_stamp = runtime_stats_.latest_enqueued_sensor_stamp;
    }
    lio_->SetLatestInputTimestamp(latest_input_stamp);

    /// NOTE: 在NCLT这种数据集中，lio内部是有缓存的，它拿到的点云不一定是最新时刻的点云
    lio_->ProcessPointCloud2(cloud, lidar_id);
    DrainLioOutputs();
}

void Localization::DrainLioOutputs() {
    // 阶段 1：取出可用 LIO 输出。
    // [localization-drain-status]
    while (true) {
        const auto status = lio_->RunDetailed();
        if (status == LaserMapping::RunStatus::kNoData) break;
        if (status != LaserMapping::RunStatus::kOutput) {
            lidar_loc_->ObserveLioHealth(lio_->IsTrackingHealthy());
            continue;
        }

        // 阶段 2：更新里程计状态。
        auto lo_state = lio_->GetState();
        // NavState 的默认可靠标记不代表本次 ESKF 观测真的通过；静止证据还须使用前端健康判据。
        // 两个值都来自刚完成的 RunDetailed，读取之间没有下一次激光更新；主状态保持原样。
        const bool lio_healthy = lio_->IsTrackingHealthy();
        ObserveLioForStaticDetector(lo_state, lio_healthy);

        auto localization_lo_state = lo_state;
        localization_lo_state.lidar_odom_reliable_ = lo_state.lidar_odom_reliable_ && lio_healthy;
        lidar_loc_->ProcessLO(localization_lo_state);
        pgo_->ProcessLidarOdom(lo_state);
        // [localization-drain-status]

        // LOG(INFO) << "LO pose: " << std::setprecision(12) << lo_state.timestamp_ << " "
        //           << lo_state.GetPose().translation().transpose();

        // 阶段 3：整理同帧数据与统计。
        auto scan = lio_->GetProjCloud();
        LidarLocInput lidar_loc_input;
        lidar_loc_input.localization_cloud = scan;
        lidar_loc_input.echo_frame = lidar_loc_->CaptureImplementFrame(*lio_, localization_lo_state);
        lidar_loc_input.publication_cloud = lio_->GetPublicationCloud();
        lidar_loc_input.frame_stats = lio_->GetCurrentFrameStats();
        {
            std::lock_guard<std::mutex> lock(arrival_mutex_);
            const auto stamp = scan->header.stamp;
            // The fused header is the earliest source, up to match_tolerance
            // before the primary header. Half a microsecond covers double conversion.
            auto arrival = primary_arrivals_.lower_bound(stamp > 500 ? stamp - 500 : 0);
            const auto tolerance = static_cast<std::uint64_t>(
                lio_->GetMultiLidarConfig().match_tolerance * 1e9) + 500;
            if (arrival != primary_arrivals_.end() && arrival->first <= stamp + tolerance) {
                lidar_loc_input.primary_received_at = arrival->second;
                primary_arrivals_.erase(primary_arrivals_.begin(), std::next(arrival));
            }
        }
        lidar_loc_input.publication_eligible = lio_->CanPublishCurrentCloud();
        const auto& selection = lio_->GetCurrentLidarSelection();
        lidar_loc_input.degraded_ndt_limit = selection.ndt_max_points;
        const auto& multi_config = lio_->GetMultiLidarConfig();
        const auto wheel_stats = lio_->GetWheelSpeedDrStats();
        {
            std::lock_guard<std::mutex> stats_lock(runtime_stats_mutex_);
            runtime_stats_.adaptive_lidar_load_enabled =
                multi_config.adaptive_load.enabled;
            runtime_stats_.adaptive_lidar_degradation_step = selection.degradation_step;
            runtime_stats_.selected_lidar_point_stride = selection.point_stride;
            runtime_stats_.selected_lidar_ids = selection.lidar_ids;
            runtime_stats_.current_frame_lidar_ids =
                lidar_loc_input.frame_stats.present_lidar_ids;
            runtime_stats_.current_frame_missing_lidar_ids =
                lidar_loc_input.frame_stats.missing_lidar_ids;
            runtime_stats_.lidar_correction_age_sec = lio_->GetLastLidarLatencySec();
            runtime_stats_.last_lio_processing_ms = lio_->GetLastFrameProcessingMs();
            runtime_stats_.adaptive_lidar_stale_drop_count =
                lio_->GetAdaptiveStaleDropCount();
            runtime_stats_.cloud_publish_min_lidars = static_cast<std::uint32_t>(
                multi_config.adaptive_load.cloud_publish_min_lidars);
            runtime_stats_.cloud_publish_eligible = lidar_loc_input.publication_eligible;
            runtime_stats_.wheel_speed_dr_enabled = lio_->GetWheelSpeedDrConfig().enabled;
            runtime_stats_.wheel_speed_dr_stats = wheel_stats;
        }

        // 阶段 4：选择并提交地图匹配帧。
        // [localization-keyframe-selection]
        if (options_.loc_on_kf_) {
            auto kf = lio_->GetKeyframe();
            if (kf == lio_kf_) {
                // LO 状态已交给定位和 PGO；关键帧未变化时只跳过本帧地图匹配。
                continue;
            }
            // [localization-keyframe-selection]

            // if (ui_) {
            //     ui_->UpdateKF(kf);
            // }

            lio_kf_ = kf;

            // auto scan = lio_->GetScanUndist();

            // [localization-map-enqueue]
            if (options_.online_mode_) {
                if (profiling::ComputeProfilingEnabled()) {
                    lidar_loc_input.enqueued_at = std::chrono::steady_clock::now();
                }
                lidar_loc_proc_cloud_.AddMessage(lidar_loc_input);
            } else {
                LidarLocProcCloud(lidar_loc_input);
            }
            // [localization-map-enqueue]
        } else {
            // auto scan = cloud;   // 这个cloud应该差一个外参

            if (options_.online_mode_) {
                if (profiling::ComputeProfilingEnabled()) {
                    lidar_loc_input.enqueued_at = std::chrono::steady_clock::now();
                }
                lidar_loc_proc_cloud_.AddMessage(lidar_loc_input);
            } else {
                LidarLocProcCloud(lidar_loc_input);
            }
        }
    }
}

bool Localization::IsMultiLidarEnabled() const { return lio_ && lio_->IsMultiLidarEnabled(); }

const MultiLidarConfig& Localization::GetMultiLidarConfig() const {
    CHECK(lio_ != nullptr);
    return lio_->GetMultiLidarConfig();
}

SO3 Localization::GetInitialLidarRotation() const {
    CHECK(lio_ != nullptr);
    return lio_->GetInitialLidarRotation();
}

SO3 Localization::GetImuToBodyRotation() const {
    CHECK(lio_ != nullptr);
    return lio_->GetImuToBodyRotation();
}

Localization::RuntimeStats Localization::GetRuntimeStats() const {
    RuntimeStats stats;
    {
        std::lock_guard<std::mutex> lock(runtime_stats_mutex_);
        stats = runtime_stats_;
    }
    {
        std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
        if (lio_ != nullptr) {
            stats.lidar_correction_age_sec = lio_->GetLastLidarLatencySec();
            stats.last_lio_processing_ms = lio_->GetLastFrameProcessingMs();
            stats.adaptive_lidar_stale_drop_count =
                lio_->GetAdaptiveStaleDropCount();
            stats.wheel_speed_dr_enabled = lio_->GetWheelSpeedDrConfig().enabled;
            stats.wheel_speed_dr_stats = lio_->GetWheelSpeedDrStats();
        }
    }
    stats.sensor_queue_pending = sensor_proc_.PendingCount();
    stats.sensor_queue_dropped = sensor_proc_.DroppedCount();
    stats.sensor_queue_processed = sensor_proc_.ProcessedCount();
    stats.localization_queue_pending = lidar_loc_proc_cloud_.PendingCount();
    stats.localization_queue_dropped = lidar_loc_proc_cloud_.DroppedCount();
    stats.localization_queue_processed = lidar_loc_proc_cloud_.ProcessedCount();
    stats.high_frequency_queue_pending = high_frequency_output_proc_.PendingCount();
    stats.high_frequency_queue_dropped = high_frequency_output_proc_.DroppedCount();
    stats.high_frequency_queue_processed = high_frequency_output_proc_.ProcessedCount();
    stats.live_output_non_monotonic_drop_count =
        live_output_timestamp_gate_.RejectedCount();
    stats.worst_live_output_timestamp_rollback_sec =
        live_output_timestamp_gate_.WorstRollbackSec();
    return stats;
}

void Localization::ObserveSensorEnqueued(double timestamp) {
    if (timestamp <= 0.0) return;
    std::lock_guard<std::mutex> lock(runtime_stats_mutex_);
    runtime_stats_.latest_enqueued_sensor_stamp =
        std::max(runtime_stats_.latest_enqueued_sensor_stamp, timestamp);
    runtime_stats_.current_sensor_lag_sec =
        runtime_stats_.latest_processed_sensor_stamp > 0.0
            ? std::max(0.0, runtime_stats_.latest_enqueued_sensor_stamp -
                                runtime_stats_.latest_processed_sensor_stamp)
            : 0.0;
    runtime_stats_.max_sensor_lag_sec =
        std::max(runtime_stats_.max_sensor_lag_sec, runtime_stats_.current_sensor_lag_sec);
}

bool Localization::ShouldThrottleLidarInput(double timestamp) {
    if (!options_.online_mode_ || online_sensor_max_lag_sec_ <= 0.0) return false;

    double lag_sec = 0.0;
    {
        std::lock_guard<std::mutex> lock(runtime_stats_mutex_);
        if (runtime_stats_.latest_enqueued_sensor_stamp > 0.0 &&
            runtime_stats_.latest_processed_sensor_stamp > 0.0) {
            lag_sec = std::max(0.0, runtime_stats_.latest_enqueued_sensor_stamp -
                                        runtime_stats_.latest_processed_sensor_stamp);
        }
    }

    bool throttled = lidar_overload_throttled_.load();
    if (!throttled && lag_sec >= online_sensor_max_lag_sec_) {
        lidar_overload_throttled_ = true;
        throttled = true;
        LOG(WARNING) << "event=LOC_SENSOR_QUEUE_LAG 传感器队列处理落后 lag_sec=" << lag_sec
                     << " sec；保留新鲜雷达输入，由有界队列淘汰过期输入";
    } else if (throttled && lag_sec <= online_sensor_resume_lag_sec_) {
        lidar_overload_throttled_ = false;
        throttled = false;
        LOG(INFO) << "event=LOC_SENSOR_QUEUE_RECOVERED 传感器队列延迟已恢复 lag_sec=" << lag_sec
                  << " sec；恢复雷达输入";
    }
    debug_event::ReportState("sensor_queue_overload", throttled,
                             "传感器队列过载",
                             "传感器队列已从过载状态恢复",
                             std::chrono::seconds(2));

    if (throttled) {
        LOG_EVERY_N(WARNING, 100) << "event=LOC_SENSOR_OVERLOAD 雷达输入处理过载 lidar_id=" << std::setprecision(14)
                                  << timestamp << "; lag_sec=" << lag_sec
                                  << ", queue_pending=" << sensor_proc_.PendingCount()
                                  << "，继续接收雷达输入";
    }
    // Never latch into a state that rejects every future lidar frame. The
    // bounded FIFO already removes the oldest stale input under overload.
    return false;
}

void Localization::ObserveSensorProcessed(double timestamp) {
    if (timestamp <= 0.0) return;
    bool severe_rollback = false;
    double rollback = 0.0;
    {
        std::lock_guard<std::mutex> lock(runtime_stats_mutex_);
        constexpr double kSevereRollbackSec = 1.0;
        rollback = runtime_stats_.latest_processed_sensor_stamp - timestamp;
        if (runtime_stats_.latest_processed_sensor_stamp > 0.0 &&
            rollback > kSevereRollbackSec) {
            severe_rollback = true;
            ++runtime_stats_.severe_timestamp_rollback_count;
            runtime_stats_.worst_timestamp_rollback_sec =
                std::max(runtime_stats_.worst_timestamp_rollback_sec, rollback);
        }
        // ROS callbacks from multiple lidar topics may arrive out of timestamp
        // order. Keep the processed frontier monotonic so a late stale message is
        // still diagnosed as a rollback without manufacturing queue lag or
        // retriggering overload admission control.
        runtime_stats_.latest_processed_sensor_stamp =
            std::max(runtime_stats_.latest_processed_sensor_stamp, timestamp);
        runtime_stats_.current_sensor_lag_sec =
            std::max(0.0, runtime_stats_.latest_enqueued_sensor_stamp -
                              runtime_stats_.latest_processed_sensor_stamp);
        runtime_stats_.max_sensor_lag_sec =
            std::max(runtime_stats_.max_sensor_lag_sec,
                     runtime_stats_.current_sensor_lag_sec);
    }
    if (severe_rollback) {
        std::ostringstream message;
        message << "已处理传感器数据的时间戳严重回退: rollback_sec="
                << rollback << ", timestamp=" << std::setprecision(16) << timestamp;
        debug_event::EmitThrottled("processed_sensor_timestamp_rollback", message.str(),
                                   std::chrono::seconds(1));
    }
}

void Localization::ObserveLioForStaticDetector(const NavState& state, bool tracking_healthy) {
    if (!imu_static_hold_enabled_ || !std::isfinite(state.timestamp_) || state.timestamp_ <= 0.0) return;
    std::lock_guard<std::mutex> lock(static_detector_mutex_);
    if (static_reset_requested_) return;  // 重置边界前排出的旧帧不能进入下一轮驻留证据。
    // 包括 double 舍入后相差不足 1 微秒的同帧状态，不重复累加计数或延长新鲜度。
    if (state.timestamp_ <= last_static_lio_stamp_ + 1e-6) return;
    const bool continuous = last_static_lio_stamp_ > 0.0 &&
                            state.timestamp_ - last_static_lio_stamp_ <= 0.4;
    last_static_lio_stamp_ = state.timestamp_;
    last_static_lio_speed_ = state.GetVel().norm();
    last_static_lio_reliable_ = tracking_healthy && state.pose_is_ok_ && state.lidar_odom_reliable_ &&
                               state.GetPose().matrix().allFinite() && std::isfinite(last_static_lio_speed_);
    static_lio_unreliable_updates_ = last_static_lio_reliable_ ? 0 : static_lio_unreliable_updates_ + 1;
    const bool valid_bias = last_static_lio_reliable_ && state.bg_.allFinite() && state.bg_.norm() < 0.2;
    static_bias_stable_updates_ = valid_bias
        ? (continuous && static_bias_stable_updates_ > 0 && (state.bg_ - static_gyro_bias_).norm() <= 0.005
               ? std::min(10, static_bias_stable_updates_ + 1) : 1)
        : 0;
    static_gyro_bias_ = state.bg_;
    if (!continuous || !last_static_lio_reliable_) {
        static_lio_poses_.clear();
        static_candidate_since_ = static_candidate_lio_stamp_ = 0.0;
    }
    if (last_static_lio_reliable_) {
        static_lio_poses_.push_back({state.timestamp_, state.GetPose(), last_static_lio_speed_});
        while (static_lio_poses_.size() > 512 ||
               state.timestamp_ - static_lio_poses_.front().timestamp > 3.0) {
            static_lio_poses_.pop_front();
        }
    }
    // 驻留和保持使用同一持续速度判据；单帧噪声不清空驻留。
    // 不可靠更新不表示速度恢复；仅可靠低速可清零，避免好坏交错永久掩盖运动。
    if (last_static_lio_reliable_) {
        static_lio_motion_updates_ = last_static_lio_speed_ > 0.08
                                         ? std::min(3, static_lio_motion_updates_ + 1) : 0;
        if (!imu_static_hold_active_ && static_lio_motion_updates_ >= 3) {
            static_candidate_since_ = static_candidate_lio_stamp_ = 0.0;
        }
    }
    if (imu_static_hold_active_) {
        if (last_static_lio_reliable_) {
            const SE3 delta = static_hold_lio_anchor_.inverse() * state.GetPose();
            // 保存最大偏离，不能让同一批输出中的往返运动掩盖曾经越界的状态。
            static_guard_rotation_ = std::max(static_guard_rotation_, delta.so3().log().norm());
            static_guard_translation_ = std::max(static_guard_translation_, delta.translation().norm());
        }
    }
}

void Localization::ObserveLidarLocForStaticDetector(const LocalizationResult& result) {
    // LidarLoc owns lidar_loc_valid_, but valid_ is only populated later by
    // PGO. Requiring valid_ here permanently prevented online static entry.
    if (!imu_static_hold_enabled_ || !result.lidar_loc_valid_ ||
        result.timestamp_ <= 0.0) {
        return;
    }
    std::lock_guard<std::mutex> lock(static_detector_mutex_);
    last_valid_lidar_loc_stamp_ = result.timestamp_;
}

bool Localization::UpdateImuStaticState(const IMUPtr& imu) {
    if (!imu_static_hold_enabled_ || !imu || !std::isfinite(imu->timestamp) || imu->timestamp <= 0.0) return false;

    constexpr double kWindowSec = 1.0;
    constexpr double kMinWindowSec = 0.8;
    constexpr double kMotionWindowSec = 0.1;
    constexpr double kMinMotionWindowSec = 0.08;
    constexpr double kEnterGyroMean = 0.025;
    constexpr double kEnterGyroStd = 0.010;
    constexpr double kEnterMeanAngularRate = 0.025;
    constexpr double kEnterAccelCv = 0.025;
    constexpr double kEnterLioSpeed = 0.05;
    constexpr double kMaxLioAgeSec = 0.4;
    constexpr double kTimestampToleranceSec = 1e-6;  // double 纪元秒的舍入误差，不放行实际未来帧。
    constexpr double kMaxHeldLioAgeSec = 0.5;
    constexpr double kDwellSec = 1.0;
    constexpr double kCooldownSec = 1.0;
    constexpr double kEnterPoseAngle = 0.2 * M_PI / 180.0;
    constexpr double kEnterPoseDistance = 0.02;
    constexpr double kHoldPoseAngle = 1.0 * M_PI / 180.0;
    constexpr double kHoldPoseDistance = 0.10;
    constexpr double kMaxValidLocAgeSec = 0.8;
    constexpr double kExitGyro = 0.05;
    constexpr double kExitAccelRatio = 0.05;
    constexpr double kMaxWheelSpeedAgeSec = 0.25;
    constexpr double kEnterWheelSpeed = 0.03;
    constexpr double kExitWheelSpeed = 0.05;
    constexpr int kExitSamples = 3;

    const StaticImuSample sample{imu->timestamp, imu->angular_velocity,
                                 imu->angular_velocity.norm(),
                                 imu->linear_acceleration.norm()};
    std::lock_guard<std::mutex> lock(static_detector_mutex_);
    const auto clear_window = [&] {
        static_imu_window_.clear();
        static_gyro_sum_ = static_gyro_sq_sum_ = 0.0;
        static_gyro_vector_sum_.setZero();
        static_accel_sum_ = static_accel_sq_sum_ = 0.0;
        static_candidate_since_ = static_candidate_lio_stamp_ = 0.0;
    };
    const auto release = [&](const char* reason) {
        if (imu_static_hold_active_) {
            LOG(WARNING) << "event=LOC_STATIC_HOLD_EXIT 退出保守 IMU 静止保持 timestamp=" << std::setprecision(16)
                         << sample.timestamp << ", reason=" << reason
                         << ", lio_speed=" << last_static_lio_speed_
                         << ", lio_age=" << sample.timestamp - last_static_lio_stamp_
                         << ", loc_age=" << sample.timestamp - last_valid_lidar_loc_stamp_
                         << ", bias_valid=" << (static_bias_stable_updates_ >= 10 && last_static_lio_reliable_ &&
                             sample.timestamp - last_static_lio_stamp_ >= -kTimestampToleranceSec &&
                             sample.timestamp - last_static_lio_stamp_ <= kMaxLioAgeSec)
                         << ", gyro=" << sample.gyro_norm
                         << ", guard_angle_deg=" << static_guard_rotation_ * 180.0 / M_PI
                         << ", guard_distance_m=" << static_guard_translation_;
            if (profiling::CausalTraceEnabled()) {
                profiling::CausalEvent event;
                event.kind = "static_decision"; event.source = "static_detector"; event.reason = reason;
                event.stamp = sample.timestamp; event.hold = false;
                profiling::RecordCausalEvent(event);
            }
            static_cooldown_until_ = sample.timestamp + kCooldownSec;
        }
        imu_static_hold_active_ = false;
        static_exit_count_ = static_lio_motion_updates_ = 0;
        static_candidate_since_ = static_candidate_lio_stamp_ = 0.0;
    };
    if (static_reset_requested_) {
        release("localization_reset");
        clear_window();
        static_lio_poses_.clear();
        static_bias_stable_updates_ = static_lio_unreliable_updates_ = 0;
        // 这里重置的是静止证据，重定位本身只重置 PGO，不重置主 LIO。
        // 保留传感器时间水位，拒绝清空之后才排出的边界前旧 LIO 状态。
        last_static_lio_stamp_ = sample.timestamp;
        last_valid_lidar_loc_stamp_ = 0.0;
        last_static_lio_reliable_ = false;
        static_reset_requested_ = false;
        static_cooldown_until_ = sample.timestamp + kCooldownSec;
    }
    const bool bad_imu = !imu->angular_velocity.allFinite() || !imu->linear_acceleration.allFinite();
    if (bad_imu || (!static_imu_window_.empty() &&
                   (sample.timestamp <= static_imu_window_.back().timestamp ||
                    sample.timestamp - static_imu_window_.back().timestamp > 0.05))) {
        release("imu_gap_or_invalid");
        clear_window();
        if (bad_imu) return false;
    }
    static_imu_window_.push_back(sample);
    static_gyro_sum_ += sample.gyro_norm;
    static_gyro_sq_sum_ += sample.gyro_norm * sample.gyro_norm;
    static_gyro_vector_sum_ += sample.angular_velocity;
    static_accel_sum_ += sample.accel_norm;
    static_accel_sq_sum_ += sample.accel_norm * sample.accel_norm;
    while (!static_imu_window_.empty() &&
           sample.timestamp - static_imu_window_.front().timestamp > kWindowSec) {
        const auto& old = static_imu_window_.front();
        static_gyro_sum_ -= old.gyro_norm;
        static_gyro_sq_sum_ -= old.gyro_norm * old.gyro_norm;
        static_gyro_vector_sum_ -= old.angular_velocity;
        static_accel_sum_ -= old.accel_norm;
        static_accel_sq_sum_ -= old.accel_norm * old.accel_norm;
        static_imu_window_.pop_front();
    }

    const double count = static_cast<double>(static_imu_window_.size());
    if (count < 2.0) { release("imu_window_incomplete"); return false; }
    const double lio_age = sample.timestamp - last_static_lio_stamp_;
    const bool fresh_lio = lio_age >= -kTimestampToleranceSec && lio_age <= kMaxLioAgeSec;
    const bool bias_valid = fresh_lio && last_static_lio_reliable_ && static_bias_stable_updates_ >= 10;
    // NavState::get_f 使用 gyro - bg；两者均为 IMU 轴、rad/s。
    // 同一次判定使用一个在线零偏快照校正两个向量均值。
    const Vec3d bias = bias_valid ? static_gyro_bias_ : Vec3d::Zero();
    const double gyro_mean = static_gyro_sum_ / count;
    const double mean_angular_rate = (static_gyro_vector_sum_ / count - bias).norm();
    const double accel_mean = static_accel_sum_ / count;
    const double gyro_std = std::sqrt(std::max(0.0, static_gyro_sq_sum_ / count - gyro_mean * gyro_mean));
    const double accel_std = std::sqrt(std::max(0.0, static_accel_sq_sum_ / count - accel_mean * accel_mean));
    const double accel_scale = std::max(1e-6, accel_mean);
    const double accel_cv = accel_std / accel_scale;
    const double accel_delta_ratio = std::abs(sample.accel_norm - accel_mean) / accel_scale;
    const double window_span = sample.timestamp - static_imu_window_.front().timestamp;
    // A long window confirms rest, but can hide steering onset or average out
    // a direction reversal. Use a short vector mean for prompt motion vetoes;
    // unlike individual gyro norms it still cancels engine vibration.
    Vec3d motion_gyro_sum = Vec3d::Zero();
    std::size_t motion_sample_count = 0;
    double motion_window_span = 0.0;
    for (auto it = static_imu_window_.rbegin(); it != static_imu_window_.rend(); ++it) {
        const double age = sample.timestamp - it->timestamp;
        if (age > kMotionWindowSec) break;
        motion_gyro_sum += it->angular_velocity;
        ++motion_sample_count;
        motion_window_span = age;
    }
    const double motion_angular_rate = (motion_gyro_sum / static_cast<double>(motion_sample_count) - bias).norm();
    const bool sustained_rotation =
        (window_span >= kMinWindowSec && mean_angular_rate >= kEnterMeanAngularRate) ||
        (motion_window_span >= kMinMotionWindowSec && motion_angular_rate >= kEnterMeanAngularRate);
    const double loc_age = sample.timestamp - last_valid_lidar_loc_stamp_;
    const bool fresh_valid_loc = loc_age >= -kTimestampToleranceSec && loc_age <= kMaxValidLocAgeSec;
    // CAN callbacks may be ahead of the serialized IMU worker. Select the
    // latest causal sample, not the latest arrival (and never a future zero).
    const StaticWheelSpeedSample* wheel_sample = nullptr;
    for (auto it = static_wheel_speed_history_.rbegin(); it != static_wheel_speed_history_.rend(); ++it) {
        if (it->timestamp <= sample.timestamp) {
            wheel_sample = &*it;
            break;
        }
    }
    const double wheel_age = wheel_sample ? sample.timestamp - wheel_sample->timestamp
                                         : std::numeric_limits<double>::infinity();
    const double wheel_speed_mps = wheel_sample ? wheel_sample->speed_mps : 0.0;
    const double wheel_imu_timestamp_delta = last_wheel_speed_stamp_ - sample.timestamp;
    const bool fresh_wheel_speed = wheel_sample && wheel_age <= kMaxWheelSpeedAgeSec;
    if (wheel_speed_observed_ && !fresh_wheel_speed &&
        !wheel_timestamp_mismatch_reported_) {
        wheel_timestamp_mismatch_reported_ = true;
        LOG(WARNING) << "event=LOC_CAN_SPEED_IGNORED 忽略 CAN 轮速，最新 CAN 与 IMU 消息头时间差 delta="
                     << std::setprecision(14) << wheel_imu_timestamp_delta
                     << " sec, selected_history_age=" << wheel_age
                     << " sec；在时间窗口内未找到可用历史样本 window=" << kMaxWheelSpeedAgeSec
                     << " sec；回退至 IMU/LIO";
    } else if (fresh_wheel_speed && wheel_timestamp_mismatch_reported_) {
        wheel_timestamp_mismatch_reported_ = false;
        LOG(INFO) << "event=LOC_CAN_SPEED_RECOVERED CAN 轮速历史数据已恢复 selected_history_age="
                  << std::setprecision(14) << wheel_age
                  << " sec, latest CAN-IMU delta=" << wheel_imu_timestamp_delta << " sec";
    }
    debug_event::ReportState("can_imu_timestamp_mismatch",
                             wheel_speed_observed_ && !fresh_wheel_speed,
                             "IMU 当前时刻未找到新鲜的 CAN 历史样本，回退至 IMU/LIO",
                             "有效的新鲜 CAN 历史样本已恢复",
                             std::chrono::seconds(1));
    const bool wheel_reports_stationary =
        fresh_wheel_speed && std::abs(wheel_speed_mps) < kEnterWheelSpeed;
    const auto trace_decision = [&](bool hold, const char* reason) {
        if (!profiling::CausalTraceEnabled()) return;
        profiling::CausalEvent event;
        event.kind = "static_decision"; event.source = "static_detector"; event.reason = reason;
        event.stamp = sample.timestamp;
        if (wheel_sample) {
            event.input_stamp = wheel_sample->timestamp;
            event.measured_v = wheel_speed_mps;
        }
        event.hold = hold;
        profiling::RecordCausalEvent(event);
    };

    if (!imu_static_hold_active_) {
        const bool stable_imu_window = gyro_mean < kEnterGyroMean &&
                                       gyro_std < kEnterGyroStd &&
                                       accel_cv < kEnterAccelCv;
        // A running loader has substantially more stationary IMU vibration
        // than the no-CAN bags. Once the motor-speed signal is present, use a
        // debounced zero wheel speed as the stationary observation and retain
        // low-speed LIO plus a fresh map match as independent safeguards. Old
        // bags without CAN continue to require the strict IMU window.
        // Zero traction speed does not rule out articulated chassis motion.
        // The vector mean rejects sustained rotation while allowing zero-mean
        // engine vibration whose per-sample gyro norm can be relatively large.
        const bool stationary_observation =
            fresh_wheel_speed
                ? wheel_reports_stationary && mean_angular_rate < kEnterMeanAngularRate
                : stable_imu_window;
        const bool enter_conditions = window_span >= kMinWindowSec && stationary_observation &&
            !sustained_rotation && bias_valid && sample.timestamp >= static_cooldown_until_ && fresh_lio &&
            fresh_valid_loc &&
            last_static_lio_reliable_ && static_lio_motion_updates_ < 3 && !static_lio_poses_.empty();
        if (!enter_conditions) {
            static_candidate_since_ = static_candidate_lio_stamp_ = 0.0;
            return false;
        }
        if (static_candidate_since_ <= 0.0) {
            static_candidate_since_ = sample.timestamp;
            static_candidate_lio_stamp_ = static_lio_poses_.back().timestamp;
            static_candidate_lio_anchor_ = static_lio_poses_.back().pose;
        }
        double previous_stamp = 0.0;
        std::vector<double> recent_speeds;
        for (const auto& item : static_lio_poses_) {
            if (item.timestamp < static_candidate_lio_stamp_) continue;
            const SE3 delta = static_candidate_lio_anchor_.inverse() * item.pose;
            if ((previous_stamp > 0.0 && item.timestamp - previous_stamp > 0.2) ||
                delta.so3().log().norm() > kEnterPoseAngle || delta.translation().norm() > kEnterPoseDistance) {
                static_candidate_since_ = static_candidate_lio_stamp_ = 0.0;
                return false;
            }
            previous_stamp = item.timestamp;
            if (item.timestamp >= sample.timestamp - kDwellSec) recent_speeds.push_back(item.speed);
        }
        // 只用本次候选内最近 1 s 的不同可靠更新。孤立速度尖峰不抹掉位姿驻留，
        // 但当前帧和窗口中位数仍须低速，避免历史静止样本掩盖刚开始的加速。
        if (sample.timestamp - static_candidate_since_ < kDwellSec || recent_speeds.size() < 8 ||
            last_static_lio_speed_ >= kEnterLioSpeed) return false;
        std::sort(recent_speeds.begin(), recent_speeds.end());
        const std::size_t middle = recent_speeds.size() / 2;
        const double median_speed = recent_speeds.size() % 2
            ? recent_speeds[middle] : (recent_speeds[middle - 1] + recent_speeds[middle]) * 0.5;
        if (median_speed < kEnterLioSpeed) {
            imu_static_hold_active_ = true;
            static_exit_count_ = 0;
            static_lio_motion_updates_ = 0;
            static_hold_lio_anchor_ = static_lio_poses_.back().pose;
            static_guard_rotation_ = static_guard_translation_ = 0.0;
            trace_decision(true, fresh_wheel_speed ? "can_stationary" : "imu_stationary");
            LOG(WARNING) << "event=LOC_STATIC_HOLD_ENTER 进入保守 IMU 静止保持 timestamp=" << std::setprecision(14)
                         << sample.timestamp << ", lio_speed=" << last_static_lio_speed_
                         << ", wheel_speed="
                         << (fresh_wheel_speed ? wheel_speed_mps : 0.0)
                          << ", wheel_observed=" << wheel_speed_observed_
                          << ", gyro_mean=" << gyro_mean
                          << ", mean_angular_rate=" << mean_angular_rate
                          << ", accel_cv=" << accel_cv
                          << ", reason=stable_pose_dwell, bias_valid=" << bias_valid
                          << ", bias_x=" << bias.x() << ", bias_y=" << bias.y() << ", bias_z=" << bias.z()
                          << ", dwell_sec=" << sample.timestamp - static_candidate_since_
                          << ", loc_age=" << loc_age
                          << ", lio_updates=" << recent_speeds.size()
                          << ", lio_speed_median=" << median_speed
                          << ", guard_angle_deg=0, guard_distance_m=0";
        }
        return imu_static_hold_active_;
    }

    if (window_span < kMinWindowSec) { release("imu_window_incomplete"); return false; }
    if (lio_age < -kTimestampToleranceSec || lio_age > kMaxHeldLioAgeSec || static_lio_unreliable_updates_ >= 3) {
        release("lio_monitor_unavailable"); return false;
    }
    if (static_guard_rotation_ >= kHoldPoseAngle || static_guard_translation_ >= kHoldPoseDistance) {
        release("lio_pose_motion"); return false;
    }
    if (static_lio_motion_updates_ >= 3) { release("lio_speed"); return false; }
    const bool inertial_motion = sample.gyro_norm > kExitGyro ||
                                 accel_delta_ratio > kExitAccelRatio;
    // Zero traction CAN must not veto sustained rotation after parking: an
    // articulated loader can steer with the drive motor stopped. The vector
    // means reject zero-mean vibration; raw IMU spikes remain gated by CAN.
    const bool imu_motion = sustained_rotation ||
                            (!wheel_reports_stationary && inertial_motion);
    const bool moving = (fresh_wheel_speed &&
                         std::abs(wheel_speed_mps) > kExitWheelSpeed) ||
                        imu_motion;
    static_exit_count_ = moving ? static_exit_count_ + 1 : 0;
    if (static_exit_count_ >= kExitSamples) {
        release(imu_motion ? "imu_motion" : "can_motion");
    }
    return imu_static_hold_active_;
}

bool Localization::ImplementAnglesEnabled() const {
    std::shared_lock<std::shared_mutex> lock(lifecycle_mutex_);
    return lidar_loc_ && lidar_loc_->ImplementAnglesEnabled();
}

void Localization::ProcessImplementAngles(double stamp_sec, double daa1_deg, double ade_deg) {
    std::shared_lock<std::shared_mutex> lock(lifecycle_mutex_);
    if (lidar_loc_ && lidar_loc_->ImplementAnglesEnabled())
        lidar_loc_->ImplementInputsBuffer().ObserveAngles(stamp_sec, daa1_deg, ade_deg);
}

void Localization::ProcessImplementSteering(double stamp_sec, double steering_mv) {
    std::shared_lock<std::shared_mutex> lock(lifecycle_mutex_);
    if (lidar_loc_ && lidar_loc_->ImplementAnglesEnabled())
        lidar_loc_->ImplementInputsBuffer().ObserveSteering(stamp_sec, steering_mv);
}

void Localization::InvalidateMotionHistory() {
    std::shared_lock<std::shared_mutex> lock(lifecycle_mutex_);
    if (lidar_loc_ && lidar_loc_->MotionValidationEnabled()) lidar_loc_->MotionHistory().Reset();
}

void Localization::SetMotionLever(const Vec3d& primary_position_body) {
    if (lidar_loc_) lidar_loc_->SetMotionLever(primary_position_body);
}

void Localization::ProcessWheelSpeed(double timestamp, double longitudinal_speed_mps,
                                     double motor_torque_nm) {
    if (!std::isfinite(timestamp) || timestamp <= 0.0 || !std::isfinite(longitudinal_speed_mps) ||
        !std::isfinite(motor_torque_nm)) {
        InvalidateMotionHistory();
        return;
    }
    if (profiling::CausalTraceEnabled()) {
        profiling::CausalEvent event;
        event.kind = "can_input"; event.source = "callback";
        event.stamp = timestamp; event.measured_v = longitudinal_speed_mps;
        event.torque = motor_torque_nm;
        profiling::RecordCausalEvent(event);
    }
    std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    if (lio_ != nullptr) {
        lio_->ProcessWheelSpeed(timestamp, longitudinal_speed_mps, motor_torque_nm);
    }
    if (lidar_loc_ && lidar_loc_->MotionValidationEnabled()) {
        lidar_loc_->MotionHistory().ObserveWheel(timestamp, longitudinal_speed_mps, motor_torque_nm);
    }
    if (!imu_static_hold_enabled_) return;
    std::lock_guard<std::mutex> lock(static_detector_mutex_);
    if (timestamp <= last_wheel_speed_stamp_) return;
    last_wheel_speed_stamp_ = timestamp;
    static_wheel_speed_history_.push_back({timestamp, longitudinal_speed_mps});
    constexpr double kHistorySec = 2.0;
    constexpr std::size_t kMaxHistorySamples = 512;
    while (!static_wheel_speed_history_.empty() &&
           (timestamp - static_wheel_speed_history_.front().timestamp > kHistorySec ||
            static_wheel_speed_history_.size() > kMaxHistorySamples)) {
        static_wheel_speed_history_.pop_front();
    }
    wheel_speed_observed_ = true;
}

void Localization::LidarLocProcCloud(const LidarLocInput& input) {
    // 阶段 1：检查模块并执行地图匹配。
    const bool profiling_enabled = profiling::ComputeProfilingEnabled();
    const double queue_wait_ms = profiling_enabled &&
                                        input.enqueued_at != std::chrono::steady_clock::time_point{}
                                    ? std::chrono::duration<double, std::milli>(
                                          std::chrono::steady_clock::now() - input.enqueued_at).count()
                                    : -1.0;
    profiling::Stopwatch outer_profile_timer(profiling_enabled);
    std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    if (lidar_loc_ == nullptr || pgo_ == nullptr) return;
    const CloudPtr& scan_undist = input.localization_cloud;

    profiling::Stopwatch process_cloud_profile_timer(profiling_enabled);
    lidar_loc_->ProcessCloud(scan_undist, input.echo_frame, input.degraded_ndt_limit);
    lio_->RecordTrackingMatchTime(lidar_loc_->TrackingMatchSeconds());
    const profiling::TimingSample process_cloud_timing = process_cloud_profile_timer.Stop();

    // 阶段 2：读取结果并检查恢复状态。
    profiling::Stopwatch result_profile_timer(profiling_enabled);
    auto res = lidar_loc_->GetLocalizationResult();
    const auto match_stats = lidar_loc_->GetLastMatchStats();
    {
        std::lock_guard<std::mutex> lock(runtime_stats_mutex_);
        if (match_stats.relocalization_attempted) ++runtime_stats_.relocalization_attempt_count;
        if (match_stats.relocalization_accepted) ++runtime_stats_.relocalization_accept_count;
        if (match_stats.relocalization_attempted) {
            runtime_stats_.last_relocalization_candidate_found = match_stats.relocalization_candidate_found;
            runtime_stats_.last_relocalization_accepted = match_stats.relocalization_accepted;
            runtime_stats_.last_relocalization_candidate_id = match_stats.relocalization_candidate_id;
            runtime_stats_.last_relocalization_score = match_stats.relocalization_score;
            runtime_stats_.last_relocalization_search_time_ms = match_stats.relocalization_search_time_ms;
            runtime_stats_.last_relocalization_reason = match_stats.relocalization_reason;
        }
    }
    // [localization-pgo-relocalization-reset]
    if (match_stats.relocalization_accepted) {
        pgo_->Reset();
        {
            std::lock_guard<std::mutex> lock(static_detector_mutex_);
            static_reset_requested_ = true;
        }
        LOG(WARNING) << "event=LOC_PGO_RESET 重定位接受后重置定位 PGO";
    }
    // [localization-pgo-relocalization-reset]
    // [localization-pgo-stationary-conflict]
    const bool stationary_map_conflict = !pgo_->CheckStationaryMapConsistency(res);
    if (stationary_map_conflict) {
        res.lidar_loc_valid_ = false;
        res.valid_ = false;
        res.status_ = LocalizationStatus::FAIL;
    }
    // [localization-pgo-stationary-conflict]
    ObserveLidarLocForStaticDetector(res);
    // LidarLoc owns lidar_loc_valid_; valid_ belongs to fused/DR outputs.
    lio_->SetLocalizationGood(res.lidar_loc_valid_ && res.status_ == LocalizationStatus::GOOD);
    const profiling::TimingSample result_timing = result_profile_timer.Stop();
    // 阶段 3：交付点云与当前缓存结果。
    // ProcessCloud() 因点云过少早退时不更新结果缓存；此处仍交付本帧点云和读取到的结果。
    profiling::Stopwatch cloud_callback_profile_timer(profiling_enabled);
    if (processed_cloud_callback_) {
        processed_cloud_callback_(input.publication_cloud, res, input.frame_stats,
                                  input.publication_eligible);
    }
    const profiling::TimingSample cloud_callback_timing = cloud_callback_profile_timer.Stop();
    // 阶段 4：更新 PGO 或请求恢复。
    profiling::Stopwatch pgo_profile_timer(profiling_enabled);
    // [localization-pgo-map-result]
    if (stationary_map_conflict) {
        // Notify the publication/telemetry boundary above before starting recovery.
        {
            std::lock_guard<std::mutex> lock(static_detector_mutex_);
            static_reset_requested_ = true;
        }
        pgo_->Reset();
        lidar_loc_->RequestGlobalRelocalization();
    } else {
        pgo_->ProcessLidarLoc(res);
    }
    // [localization-pgo-map-result]
    const profiling::TimingSample pgo_timing = pgo_profile_timer.Stop();

    // 阶段 5：记录时延并通知状态。
    double primary_to_pgo_ms = -1.0;
    if (input.primary_received_at != std::chrono::steady_clock::time_point{}) {
        const auto completed_at = std::chrono::steady_clock::now();
        primary_to_pgo_ms = std::chrono::duration<double, std::milli>(
            completed_at - input.primary_received_at).count();
        if (res.lidar_loc_valid_ && res.status_ == LocalizationStatus::GOOD && !match_stats.relocalization_accepted) {
            if (primary_to_pgo_ms >= 100.0) ++lidar_deadline_misses_;
            profiling::TimingSample sample;
            sample.valid = true;
            sample.wall_ms = primary_to_pgo_ms;
            const auto summary = lidar_end_to_end_window_.Add({sample}, completed_at);
            if (summary) {
                const auto& wall = summary->stages.front().wall_ms;
                // Low-rate production telemetry; CPU is not measured by this wall-clock ledger.
                LOG(INFO) << std::fixed << std::setprecision(6)
                          << "COMPUTE_BENCH_SUMMARY module=lidar_end_to_end phase=tracking"
                          << " window_s=" << summary->window_s << " samples=" << wall.count
                          << " mean_ms=" << wall.mean << " p95_ms=" << wall.p95
                          << " p99_ms=" << wall.p99 << " max_ms=" << wall.max
                          << " healthy_observation_rate_hz=" << wall.count / summary->window_s
                          << " deadline_misses_total=" << lidar_deadline_misses_
                          << " sensor_queue_dropped_total=" << sensor_proc_.DroppedCount()
                          << " lidar_queue_dropped_total=" << lidar_loc_proc_cloud_.DroppedCount();
            }
        }
    }

    if (ui_) {
        // Twi with Til, here pose means Twl, thus Til=I
        ui_->UpdateScan(scan_undist, res.pose_);
    }

    if (loc_state_callback_) {
        auto loc_state = std::make_shared<std_msgs::msg::Int32>();
        loc_state->data = static_cast<int>(res.status_);
        if (!profiling::ReduceNonessentialOverhead()) {
            LOG(INFO) << "event=LOC_STATE 定位状态 loc_state: " << loc_state->data;
        }
        loc_state_callback_(*loc_state);
    }
    lifecycle_lock.unlock();

    if (profiling_enabled) {
        const profiling::TimingSample outer_timing = outer_profile_timer.Stop();
        LOG(INFO) << std::fixed << std::setprecision(6) << "COMPUTE_BENCH_FRAME module=lidar_loc_pipeline"
                  << " frame_id=" << scan_undist->header.stamp
                  << " primary_to_pgo_ms=" << primary_to_pgo_ms
                  << " queue_wait_ms=" << queue_wait_ms
                  << " timestamp_s=" << res.timestamp_
                  << " localization_points=" << (scan_undist ? scan_undist->size() : 0)
                  << " lidar_valid=" << res.lidar_loc_valid_
                  << " publication_points="
                  << (input.publication_cloud ? input.publication_cloud->size() : 0)
                  << " status=" << static_cast<int>(res.status_)
                  << " valid=" << res.valid_
                  << " confidence=" << res.confidence_
                  << " relocalization_attempted=" << match_stats.relocalization_attempted
                  << " relocalization_accepted=" << match_stats.relocalization_accepted
                  << ' ' << profiling::FormatTimingSample("process_cloud", process_cloud_timing)
                  << ' ' << profiling::FormatTimingSample("result_bookkeeping", result_timing)
                  << ' ' << profiling::FormatTimingSample("cloud_callback", cloud_callback_timing)
                  << ' ' << profiling::FormatTimingSample("pgo", pgo_timing)
                  << ' ' << profiling::FormatTimingSample("outer", outer_timing)
                  << " queue_pending=" << lidar_loc_proc_cloud_.PendingCount()
                  << " queue_dropped_total=" << lidar_loc_proc_cloud_.DroppedCount()
                  << " queue_processed_total=" << lidar_loc_proc_cloud_.ProcessedCount();
    }

    // cv::Mat img(100, 100, CV_8UC3, cv::Scalar(255, 255, 255));
    // cv::imshow("img", img);
    // cv::waitKey(0);
}

void Localization::ProcessIMUMsg(IMUPtr imu) {
    std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    // [localization-imu-enqueue]
    if (options_.online_mode_) {
        ObserveSensorEnqueued(imu ? imu->timestamp : 0.0);
        sensor_proc_.AddMessage({imu, nullptr, 0, true,
                                profiling::ComputeProfilingEnabled() ? std::chrono::steady_clock::now()
                                                                     : std::chrono::steady_clock::time_point{}});
        return;
    }
    // [localization-imu-enqueue]
    lifecycle_lock.unlock();
    ProcessIMUData(std::move(imu));
}

void Localization::ProcessIMUData(IMUPtr imu) {
    // 阶段 1：串行检查 IMU 输入。
    const bool profiling_enabled = profiling::ComputeProfilingEnabled();
    profiling::Stopwatch outer_profile_timer(profiling_enabled);
    const auto wait_started = profiling::CausalTraceEnabled() ? std::chrono::steady_clock::now()
                                                            : std::chrono::steady_clock::time_point{};
    const double trace_stamp = imu ? imu->timestamp : 0.0;
    std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    profiling::TraceLockWait("imu_lifecycle", trace_stamp, wait_started);
    const auto processing_started = wait_started == std::chrono::steady_clock::time_point{}
        ? wait_started : std::chrono::steady_clock::now();
    UL lock(processing_mutex_);
    profiling::TraceLockWait("imu_processing", trace_stamp, processing_started);

    if (lidar_loc_ == nullptr || lio_ == nullptr || pgo_ == nullptr) {
        return;
    }

    if (!imu || !std::isfinite(imu->timestamp) || imu->timestamp <= 0.0 ||
        !imu->angular_velocity.allFinite() || !imu->linear_acceleration.allFinite()) return;
    double this_imu_time = imu->timestamp;
    if (last_imu_time_ > 0 && this_imu_time < last_imu_time_) {
        LOG(WARNING) << "IMU 时间异常：" << this_imu_time << ", last: " << last_imu_time_;
        std::ostringstream message;
        message << "拒绝 IMU 时间戳回退: rollback_sec="
                << last_imu_time_ - this_imu_time;
        debug_event::EmitThrottled("imu_timestamp_rollback", message.str(),
                                   std::chrono::seconds(1));
        return;
    }
    if (this_imu_time == last_imu_time_) return;
    last_imu_time_ = this_imu_time;

    // 阶段 2：更新预测并排出 LIO 帧。
    /// 里程计处理IMU
    double latest_input_stamp = 0.0;
    {
        std::lock_guard<std::mutex> stats_lock(runtime_stats_mutex_);
        latest_input_stamp = runtime_stats_.latest_enqueued_sensor_stamp;
    }
    lio_->SetLatestInputTimestamp(latest_input_stamp);
    profiling::Stopwatch lio_imu_profile_timer(profiling_enabled);
    // [localization-imu-drain]
    lio_->ProcessIMU(imu);
    const profiling::TimingSample lio_imu_timing = lio_imu_profile_timer.Stop();

    // A scan waiting for this IMU has an earlier timestamp than the current
    // IMU prediction. Publish the completed LIO output first so PGO observes
    // relative poses in sensor-time order.
    profiling::Stopwatch drain_lio_profile_timer(profiling_enabled);
    DrainLioOutputs();
    // [localization-imu-drain]
    const profiling::TimingSample drain_lio_timing = drain_lio_profile_timer.Stop();

    // 阶段 3：检查预测位姿并更新静止状态。
    /// 这里需要 IMU predict，否则没法process DR了
    profiling::Stopwatch state_profile_timer(profiling_enabled);
    auto dr_state = lio_->GetIMUState();

    profiling::TimingSample state_timing;
    profiling::TimingSample lidar_loc_dr_timing;
    profiling::TimingSample pgo_dr_timing;
    const auto emit_imu_profile = [&](const char* phase) {
        const profiling::TimingSample outer_timing = outer_profile_timer.Stop();
        lock.unlock();
        lifecycle_lock.unlock();
        if (!profiling_enabled) return;
        const auto summary = imu_dr_timing_window_.Add(
            {lio_imu_timing, drain_lio_timing, state_timing, lidar_loc_dr_timing,
             pgo_dr_timing, outer_timing});
        if (summary) {
            LOG(INFO) << "COMPUTE_BENCH_SUMMARY module=imu_dr_pipeline"
                      << " phase=" << phase
                      << " timestamp_s=" << (imu ? imu->timestamp : 0.0)
                      << ' ' << profiling::FormatTimingWindow(*summary)
                      << " sensor_queue_pending=" << sensor_proc_.PendingCount()
                      << " sensor_queue_dropped_total=" << sensor_proc_.DroppedCount()
                      << " lidar_loc_queue_pending=" << lidar_loc_proc_cloud_.PendingCount()
                      << " lidar_loc_queue_dropped_total=" << lidar_loc_proc_cloud_.DroppedCount()
                      << " output_queue_pending=" << high_frequency_output_proc_.PendingCount()
                      << " output_queue_dropped_total=" << high_frequency_output_proc_.DroppedCount()
                      << " output_queue_processed_total=" << high_frequency_output_proc_.ProcessedCount();
        }
    };

    if (!dr_state.pose_is_ok_) {
        state_timing = state_profile_timer.Stop();
        emit_imu_profile("waiting_for_pose");
        return;
    }

    const bool static_hold_active = UpdateImuStaticState(imu);
    debug_event::ReportState(
        "imu_static_hold", static_hold_active,
        "已进入保守 IMU 静止保持状态",
        "已退出保守 IMU 静止保持状态",
        std::chrono::seconds(1));
    lio_->SetIMUStaticHold(static_hold_active);
    dr_state = lio_->GetIMUState();
    if (static_hold_active) {
        dr_state.is_parking_ = true;
    }
    state_timing = state_profile_timer.Stop();

    /// 如果没有odm, 用lio替代DR

    // LOG(INFO) << "dr state: " << std::setprecision(12) << dr_state.timestamp_ << " "
    //           << dr_state.GetPose().translation().transpose()
    //           << ", q=" << dr_state.GetPose().unit_quaternion().coeffs().transpose();

    // 阶段 4：分别交付地图定位与 PGO。
    // Lidar localization must continue matching while parked so freshness and
    // relocalization are based on real scans, not on a synthetic parking flag.
    auto lidar_loc_dr_state = dr_state;
    lidar_loc_dr_state.is_parking_ = false;
    profiling::Stopwatch lidar_loc_dr_profile_timer(profiling_enabled);
    lidar_loc_->ProcessDR(lidar_loc_dr_state);
    lidar_loc_dr_timing = lidar_loc_dr_profile_timer.Stop();
    profiling::Stopwatch pgo_dr_profile_timer(profiling_enabled);
    pgo_->ProcessDR(dr_state);
    pgo_dr_timing = pgo_dr_profile_timer.Stop();
    emit_imu_profile("tracking");
}

// void Localization::ProcessOdomMsg(const nav_msgs::msg::Odometry::SharedPtr odom_msg) {
//     std::shared_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
//     UL lock(processing_mutex_);
//
//     if (lidar_loc_ == nullptr || lio_ == nullptr || pgo_ == nullptr) {
//         return;
//     }
//     double this_odom_time = ToSec(odom_msg->header.stamp);
//     if (last_odom_time_ > 0 && this_odom_time < last_odom_time_) {
//         LOG(WARNING) << "Odom Time Abnormal:" << this_odom_time << ", last: " << last_odom_time_;
//     }
//     last_odom_time_ = this_odom_time;
//
//     lio_->ProcessOdometry(odom_msg);
//
//     if (!lio_->GetbOdomHF()) {
//         return;
//     }
//
//     auto dr_state = lio_->GetStateHF(mapping::FasterLioMapping::kHFStateOdomFiltered);
//
//     constexpr auto kThVbrbStill = 0.03;  // 0.08;
//     constexpr auto kThOmegaStill = 0.03;
//     if (dr_state.Getvwi().norm() < kThVbrbStill && dr_state.Getwii().norm() < kThOmegaStill) {
//         dr_state.is_parking_ = true;
//         dr_state.Setvwi(Vec3d::Zero());
//         dr_state.Setwii(Vec3d::Zero());
//     }
//
//     lidar_loc_->ProcessDR(dr_state);
//     pgo_->ProcessDR(dr_state);
// }

void Localization::Finish() {
    // [localization-finish-order]
    sensor_proc_.Quit();
    lidar_loc_proc_cloud_.Quit();
    high_frequency_output_proc_.Quit();
    if (options_.output_min_interval_.count()) {
        LOG(INFO) << "在线定位输出合并统计 interval_ms=" << options_.output_min_interval_.count()
                  << " coalesced=" << high_frequency_output_proc_.CoalescedCount()
                  << " queue_dropped=" << high_frequency_output_proc_.DroppedCount()
                  << " processed=" << high_frequency_output_proc_.ProcessedCount();
    }
    std::unique_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    if (lidar_loc_) lidar_loc_->Finish();
    if (ui_) {
        ui_->Quit();
    }
    // [localization-finish-order]
}

void Localization::SetExternalPose(const Eigen::Quaterniond& q, const Eigen::Vector3d& t) {
    // Drain map matching and its callbacks before replacing the initialization
    // request. A shared lock allowed an older match to overwrite this reset.
    // Keep the established lifecycle -> processing lock order.
    std::unique_lock<std::shared_mutex> lifecycle_lock(lifecycle_mutex_);
    UL lock(processing_mutex_);
    /// 设置外部重定位的pose
    if (lidar_loc_) {
        lidar_loc_->SetInitialPose(SE3(q, t));
        if (pgo_) pgo_->Reset();
    }
    {
        std::lock_guard<std::mutex> static_lock(static_detector_mutex_);
        static_reset_requested_ = true;
    }
}

void Localization::SetTFCallback(Localization::TFCallback&& callback) { tf_callback_ = callback; }

void Localization::SetLocalizationResultCallback(Localization::LocalizationResultCallback&& callback) {
    localization_result_callback_ = std::move(callback);
}

void Localization::SetGlobalLocalizationResultCallback(Localization::LocalizationResultCallback&& callback) {
    global_localization_result_callback_ = std::move(callback);
}

void Localization::SetProcessedCloudCallback(Localization::ProcessedCloudCallback&& callback) {
    processed_cloud_callback_ = std::move(callback);
}

void Localization::SetLocStateCallback(Localization::LocStateCallback&& callback) {
    loc_state_callback_ = std::move(callback);
}

}  // namespace lightning::loc
