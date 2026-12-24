/**
 * @file lidar_loc.cc
 * @brief 激光地图定位、重定位与结果维护的实现。
 * @see lightning::loc::LidarLoc
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <execution>
#include <filesystem>
#include <limits>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include <pcl/common/transforms.h>
#include <pcl/filters/passthrough.h>
#include <pcl/io/pcd_io.h>
#include <pcl/kdtree/kdtree_flann.h>
#include <pcl/pcl_base.h>
#include <pcl/registration/ndt.h>
#include <yaml-cpp/yaml.h>

#include "pclomp/ndt_omp_impl.hpp"
#include "pclomp/voxel_grid_covariance_omp_impl.hpp"

#include "core/localization/lidar_loc/lidar_loc.h"
#include "core/lio/multi_lidar_fusion.h"
#include "core/lio/laser_mapping.h"
#include "common/debug_event.h"
#include "common/pcd_io.h"

#include <opencv2/highgui.hpp>
#include <opencv2/imgcodecs.hpp>
#include <opencv2/imgproc.hpp>

#include "glog/logging.h"
#include "core/localization/btc_relocalizer.h"
#include "core/localization/solid_relocalizer.h"
#include "core/maps/map_frame.h"
#include "core/localization/runtime_dtc.h"
#include "io/file_io.h"
#include "io/yaml_io.h"
#include "ui/pangolin_window.h"
#include "utils/compute_budget.h"
#include "utils/thread_scheduling.h"
#include "utils/relocalization_channel.h"
#include "utils/match_failure_recorder.h"
#include "diagnostic_build_info.h"
#include "utils/timer.h"

namespace lightning::loc {
namespace {

/// 创建非拥有的点云视图；使用期间须保持点云有效。
diagnostics::MatchFailureRecorder::CloudView EvidenceCloud(const CloudPtr& cloud) {
    return {cloud.get(), cloud ? cloud->size() : 0, [](const void* data, std::size_t index) {
        const auto& point = static_cast<const PointCloudType*>(data)->points[index];
        return diagnostics::MatchFailureRecorder::Point{point.x, point.y, point.z,
                                                       static_cast<std::uint32_t>(point.lidar_id)};
    }};
}

/// 将位姿矩阵复制为取证记录使用的行主序数组。
diagnostics::MatchFailureRecorder::Pose EvidencePose(const SE3& pose) {
    diagnostics::MatchFailureRecorder::Pose result;
    const auto matrix = pose.matrix();
    for (unsigned row = 0; row < 4; ++row)
        for (unsigned col = 0; col < 4; ++col) result[row*4+col] = matrix(row,col);
    return result;
}

/// 从配置读取雷达到 IMU 的外参；旋转或平移长度错误时抛出异常。
SE3 ReadLidarToImu(const YAML::Node& root) {
    Mat3d rotation = Mat3d::Identity();
    Vec3d translation = Vec3d::Zero();
    const YAML::Node fasterlio = root["fasterlio"];
    if (fasterlio && fasterlio["extrinsic_R"]) {
        const auto values = fasterlio["extrinsic_R"].as<std::vector<double>>();
        if (values.size() != 9) throw std::runtime_error("fasterlio.extrinsic_R must have 9 values");
        for (int row = 0; row < 3; ++row) {
            for (int col = 0; col < 3; ++col) rotation(row, col) = values[row * 3 + col];
        }
    }
    if (fasterlio && fasterlio["extrinsic_T"]) {
        const auto values = fasterlio["extrinsic_T"].as<std::vector<double>>();
        if (values.size() != 3) throw std::runtime_error("fasterlio.extrinsic_T must have 3 values");
        translation = Vec3d(values[0], values[1], values[2]);
    }
    return SE3(Quatd(rotation).normalized(), translation);
}

/// 累加有效计时样本；未测量样本跳过。
void AccumulateTiming(profiling::TimingSample& target,
                      const profiling::TimingSample& sample) {
    if (!sample.valid) return;
    target.valid = true;
    target.wall_ms += sample.wall_ms;
    target.thread_cpu_ms += sample.thread_cpu_ms;
    target.process_cpu_ms += sample.process_cpu_ms;
}

}  // namespace

LidarLoc::LidarLoc(LidarLoc::Options options) : options_(options) {
    pcl_ndt_.reset(new NDTType());
    pcl_ndt_->setResolution(1.0);
    pcl_ndt_->setNeighborhoodSearchMethod(pclomp::DIRECT7);
    pcl_ndt_->setOulierRatio(0.45);
    pcl_ndt_->setStepSize(0.1);
    pcl_ndt_->setTransformationEpsilon(0.01);
    pcl_ndt_->setMaximumIterations(20);
    pcl_ndt_->setNumThreads(compute_budget_.ndt_threads);

    pcl_ndt_rough_.reset(new NDTType());
    pcl_ndt_rough_->setResolution(5.0);
    pcl_ndt_rough_->setNeighborhoodSearchMethod(pclomp::DIRECT7);
    pcl_ndt_rough_->setStepSize(0.1);
    pcl_ndt_rough_->setMaximumIterations(4);
    pcl_ndt_rough_->setNumThreads(compute_budget_.ndt_threads);

    pcl_icp_.reset(new ICPType());
    pcl_icp_->setMaximumIterations(4);
    pcl_icp_->setTransformationEpsilon(0.01);

    LOG(INFO) << "event=LOC_MATCHER 使用 NDT_OMP 匹配器"
              << ", MaximumIterations is: " << pcl_ndt_->getMaximumIterations();
}

LidarLoc::~LidarLoc() {
    // 写入器读取验证地图，先停止写入再释放地图。
    if (overlap_observation_recorder_) overlap_observation_recorder_->Stop();
    if (match_failure_recorder_) match_failure_recorder_->Stop();
    if (update_map_thread_.joinable()) {
        update_map_quit_ = true;
        update_map_thread_.join();
    }

    recover_pose_out_.close();
}

bool LidarLoc::Init(const std::string& config_path) {
    const auto map_failed = [this]() {
        if (options_.runtime_dtc) options_.runtime_dtc->MarkMapFailed();
        return false;
    };
    // 阶段 1：读取预算并检查地图元数据。
    YAML_IO yaml(config_path);
    const YAML::Node root = YAML::LoadFile(config_path);
    compute::ComputeBudget compute_budget;
    std::string compute_budget_error;
    if (!compute::LoadComputeBudget(root, compute_budget, &compute_budget_error)) {
        LOG(ERROR) << "event=LOC_COMPUTE_CONFIG_INVALID 算力预算配置无效 detail=" << compute_budget_error;
        return false;
    }
    // 仅用于固定主雷达的单帧跟踪。混合来源、历史关键帧投影和通用配置不启用。
    const auto multi = root["multi_lidar"];
    const auto faster = root["fasterlio"];
    const bool fixed_front = multi && multi["enabled"].as<bool>(false) &&
        multi["primary_lidar_id"].as<int>(-1) == 0 && multi["adaptive_load"] &&
        multi["adaptive_load"]["enabled"].as<bool>(false) &&
        multi["adaptive_load"]["tracking_lidar_count"].as<int>(0) == 1 &&
        faster && !faster["proj_kfs"].as<bool>(false);
    implement_inputs_.Reset();
    std::string echo_error;
    if (!implement_filter_.Configure(fixed_front ? root : YAML::Node(YAML::NodeType::Map), &echo_error)) {
        LOG(ERROR) << "event=LOC_IMPLEMENT_CONFIG_INVALID 作业装置过滤配置无效 detail=" << echo_error;
        return false;
    }
    LOG(INFO) << "event=LOC_IMPLEMENT_CONFIG 作业装置回波过滤 mode=" << implement_filter_.Mode()
              << " fixed_front=" << fixed_front
              << " vehicle_model=" << (ImplementAnglesEnabled() ? "sw956e" : "none");
    compute_budget_ = compute_budget;
    pcl_ndt_->setNumThreads(compute_budget_.ndt_threads);
    pcl_ndt_rough_->setNumThreads(compute_budget_.ndt_threads);
    LOG(INFO) << "event=LOC_COMPUTE_CONFIG 激光定位算力预算 ndt_threads=" << compute_budget_.ndt_threads
              << " ndt_max_points=" << compute_budget_.ndt_max_points
              << " ndt_retry_max_points=" << compute_budget_.ndt_retry_max_points;
    map_frame::ExportOptions export_options;
    std::string map_frame_error;
    if (!map_frame::ReadExportOptions(root, export_options, map_frame_error)) {
        LOG(ERROR) << "event=LOC_MAP_FRAME_INVALID 定位地图坐标系无效 detail=" << map_frame_error;
        return false;
    }
    if (export_options.normalize_start_ground_z) {
        map_frame::Metadata metadata;
        if (!map_frame::LoadMetadata(
                options_.map_option_.map_path_, metadata, map_frame_error)) {
            LOG(ERROR) << "event=LOC_MAP_FRAME_INVALID 定位地图坐标系无效 detail=" << map_frame_error;
            return map_failed();
        }
    }
    // 阶段 2：读取跟踪与重定位门控。
    options_.map_option_.enable_dynamic_polygon_ = yaml.GetValue<bool>("maps", "with_dyn_area");
    options_.map_option_.max_pts_in_dyn_chunk_ = yaml.GetValue<int>("maps", "max_pts_dyn_chunk");
    options_.map_option_.load_map_size_ = yaml.GetValue<int>("maps", "load_map_size");
    options_.map_option_.unload_map_size_ = yaml.GetValue<int>("maps", "unload_map_size");
    if (options_.runtime_dtc && (options_.map_option_.load_map_size_ < 0 ||
        options_.map_option_.unload_map_size_ < options_.map_option_.load_map_size_)) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID 地图半径必须满足 0 <= load_map_size <= unload_map_size";
        return false;
    }

    options_.update_kf_dis_ = yaml.GetValue<double>("lidar_loc", "update_kf_dis");
    options_.update_lidar_loc_score_ = yaml.GetValue<double>("lidar_loc", "update_lidar_loc_score");
    options_.min_init_confidence_ = yaml.GetValue<float>("lidar_loc", "min_init_confidence");
    if (root["lidar_loc"] && root["lidar_loc"]["min_tracking_confidence"]) {
        options_.min_tracking_confidence_ = root["lidar_loc"]["min_tracking_confidence"].as<float>();
    } else {
        options_.min_tracking_confidence_ = options_.min_init_confidence_;
    }
    if (root["relocalization"] && root["relocalization"]["lost_frame_threshold"]) {
        options_.relocalization_lost_frame_threshold_ =
            std::max(1, root["relocalization"]["lost_frame_threshold"].as<int>());
    }
    const YAML::Node relocalization = root["relocalization"];
    const bool three_lidars = multi && multi["enabled"].as<bool>(false) && multi["adaptive_load"] &&
        multi["adaptive_load"]["enabled"].as<bool>(false) &&
        multi["adaptive_load"]["tracking_lidar_count"].as<int>(0) == 3;
    options_.regional_validation_ = three_lidars && relocalization &&
        relocalization["regional_validation"].as<bool>(false);
    options_.motion_validation_ = three_lidars && relocalization &&
        relocalization["motion_validation"].as<bool>(false);
    seen_integration_reset_ = 0;
    options_.reacquire_after_lio_reset_ = relocalization &&
        relocalization["reacquire_after_lio_reset"].as<bool>(false);
    relocalization_backend_name_ = relocalization && relocalization["backend"]
                                        ? relocalization["backend"].as<std::string>()
                                        : "btc";
    if (relocalization && relocalization["enable_map_consistency"]) {
        options_.enable_relocalization_map_consistency_ =
            relocalization["enable_map_consistency"].as<bool>();
    }
    if (root["lidar_loc"] && root["lidar_loc"]["map_overlap_check_enabled"]) {
        options_.tracking_map_overlap_check_enabled_ =
            root["lidar_loc"]["map_overlap_check_enabled"].as<bool>();
    }
    if (root["lidar_loc"] && root["lidar_loc"]["tracking_map_max_gravity_angle_deg"]) {
        try {
            options_.tracking_map_max_gravity_angle_deg_ =
                root["lidar_loc"]["tracking_map_max_gravity_angle_deg"].as<double>();
        } catch (const YAML::Exception& error) {
            LOG(ERROR) << "event=LOC_CONFIG_INVALID 跟踪重力夹角配置无法解析 key=lidar_loc.tracking_map_max_gravity_angle_deg detail=" << error.what();
            return false;
        }
    }
    std::string tracking_gravity_error;
    if (!diagnostics::ConvertTrackingMaxGravityAngleDeg(
            options_.tracking_map_max_gravity_angle_deg_,
            &options_.tracking_map_min_gravity_alignment_cos_, &tracking_gravity_error)) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID 跟踪重力夹角配置无效 detail=" << tracking_gravity_error;
        return false;
    }
    if (relocalization && relocalization["map_bounds_margin"]) {
        options_.relocalization_bounds_margin_ = relocalization["map_bounds_margin"].as<double>();
    }
    if (relocalization && relocalization["map_nearest_neighbor_distance"]) {
        options_.relocalization_nearest_neighbor_distance_ =
            relocalization["map_nearest_neighbor_distance"].as<double>();
    }
    if (relocalization && relocalization["map_min_inside_xy_ratio"]) {
        options_.relocalization_min_inside_xy_ratio_ =
            relocalization["map_min_inside_xy_ratio"].as<double>();
    }
    if (relocalization && relocalization["map_min_overlap_ratio"]) {
        options_.relocalization_min_overlap_ratio_ =
            relocalization["map_min_overlap_ratio"].as<double>();
    }
    options_.relocalization_precheck_min_overlap_ratio_ =
        options_.relocalization_min_overlap_ratio_;
    if (relocalization && relocalization["map_precheck_min_overlap_ratio"]) {
        options_.relocalization_precheck_min_overlap_ratio_ =
            relocalization["map_precheck_min_overlap_ratio"].as<double>();
    }
    // 全局特征匹配已通过几何门控；所选后端可覆盖自己的重合率阈值。
    const YAML::Node backend_relocalization =
        relocalization ? relocalization[relocalization_backend_name_]
                       : YAML::Node();
    if (backend_relocalization &&
        backend_relocalization["map_min_overlap_ratio"]) {
        options_.relocalization_min_overlap_ratio_ =
            backend_relocalization["map_min_overlap_ratio"].as<double>();
    }
    if (backend_relocalization &&
        backend_relocalization["map_precheck_min_overlap_ratio"]) {
        options_.relocalization_precheck_min_overlap_ratio_ =
            backend_relocalization["map_precheck_min_overlap_ratio"]
                .as<double>();
    }

    if (backend_relocalization &&
        backend_relocalization["max_refinement_candidates"]) {
        options_.relocalization_max_refinement_candidates_ =
            backend_relocalization["max_refinement_candidates"].as<int>();
    }
    if (relocalization && relocalization["refinement_time_budget_ms"])
        options_.relocalization_refinement_time_budget_ms_ = relocalization["refinement_time_budget_ms"].as<double>();
    if (relocalization && relocalization["reject_ambiguous"])
        options_.relocalization_reject_ambiguous_ = relocalization["reject_ambiguous"].as<bool>();
    if (relocalization && relocalization["candidate_separation_m"])
        options_.relocalization_candidate_separation_m_ = relocalization["candidate_separation_m"].as<double>();
    if (relocalization && relocalization["candidate_separation_deg"])
        options_.relocalization_candidate_separation_deg_ = relocalization["candidate_separation_deg"].as<double>();
    if (relocalization && relocalization["map_min_gravity_alignment_cos"]) {
        options_.relocalization_min_gravity_alignment_cos_ =
            relocalization["map_min_gravity_alignment_cos"].as<double>();
    }
    if (relocalization && relocalization["map_consistency_max_points"]) {
        options_.relocalization_map_consistency_max_points_ =
            relocalization["map_consistency_max_points"].as<int>();
    }
    options_.relocalization_precheck_max_points_ =
        options_.relocalization_map_consistency_max_points_;
    if (backend_relocalization &&
        backend_relocalization["map_precheck_max_points"]) {
        options_.relocalization_precheck_max_points_ =
            backend_relocalization["map_precheck_max_points"].as<int>();
    }
    if (relocalization && relocalization["validation_workers"]) {
        options_.relocalization_validation_workers_ =
            relocalization["validation_workers"].as<int>();
    }
    if (relocalization && relocalization["confirmation_count"]) {
        options_.relocalization_confirmation_count_ =
            relocalization["confirmation_count"].as<int>();
    }
    if (relocalization && relocalization["confirmation_max_translation"]) {
        options_.relocalization_confirmation_max_translation_ =
            relocalization["confirmation_max_translation"].as<double>();
    }
    if (relocalization && relocalization["confirmation_max_rotation_deg"]) {
        options_.relocalization_confirmation_max_rotation_deg_ =
            relocalization["confirmation_max_rotation_deg"].as<double>();
    }
    if (relocalization && relocalization["confirmation_max_interval"]) {
        options_.relocalization_confirmation_max_interval_ =
            relocalization["confirmation_max_interval"].as<double>();
    }
    if (relocalization && relocalization["refinement_backend"]) {
        options_.relocalization_refinement_backend_ =
            relocalization["refinement_backend"].as<std::string>();
    }
    if (options_.relocalization_refinement_backend_ != "ndt" &&
        options_.relocalization_refinement_backend_ != "plane_icp") {
        LOG(ERROR) << "event=LOC_REFINER_UNSUPPORTED 不支持的重定位精配准后端 backend="
                   << options_.relocalization_refinement_backend_;
        return false;
    }
    // 阶段 3：读取候选细化参数。
    const YAML::Node plane_icp =
        relocalization ? relocalization["plane_icp"] : YAML::Node();
    auto& plane_options = options_.relocalization_plane_icp_options_;
    if (plane_icp && plane_icp["target_voxel_size"]) {
        plane_options.target_voxel_size =
            plane_icp["target_voxel_size"].as<double>();
    }
    if (plane_icp && plane_icp["source_voxel_size"]) {
        plane_options.source_voxel_size =
            plane_icp["source_voxel_size"].as<double>();
    }
    if (plane_icp && plane_icp["plane_fit_threshold"]) {
        plane_options.plane_fit_threshold =
            plane_icp["plane_fit_threshold"].as<double>();
    }
    if (plane_icp && plane_icp["coarse_max_correspondence_distance"]) {
        plane_options.coarse_max_correspondence_distance =
            plane_icp["coarse_max_correspondence_distance"].as<double>();
    }
    if (plane_icp && plane_icp["fine_max_correspondence_distance"]) {
        plane_options.fine_max_correspondence_distance =
            plane_icp["fine_max_correspondence_distance"].as<double>();
    }
    if (plane_icp && plane_icp["huber_delta"]) {
        plane_options.huber_delta = plane_icp["huber_delta"].as<double>();
    }
    if (plane_icp && plane_icp["max_rmse"]) {
        plane_options.max_rmse = plane_icp["max_rmse"].as<double>();
    }
    if (plane_icp && plane_icp["coarse_max_iterations"]) {
        plane_options.coarse_max_iterations =
            plane_icp["coarse_max_iterations"].as<int>();
    }
    if (plane_icp && plane_icp["fine_max_iterations"]) {
        plane_options.fine_max_iterations =
            plane_icp["fine_max_iterations"].as<int>();
    }
    if (plane_icp && plane_icp["min_matches"]) {
        plane_options.min_matches = plane_icp["min_matches"].as<int>();
    }
    if (plane_icp && plane_icp["min_inlier_ratio"]) {
        plane_options.min_inlier_ratio =
            plane_icp["min_inlier_ratio"].as<double>();
    }
    if (plane_icp && plane_icp["translation_convergence"]) {
        plane_options.translation_convergence =
            plane_icp["translation_convergence"].as<double>();
    }
    if (plane_icp && plane_icp["rotation_convergence_deg"]) {
        plane_options.rotation_convergence_deg =
            plane_icp["rotation_convergence_deg"].as<double>();
    }
    if (plane_icp && plane_icp["min_normalized_hessian_eigenvalue"]) {
        plane_options.min_normalized_hessian_eigenvalue =
            plane_icp["min_normalized_hessian_eigenvalue"].as<double>();
    }
    if (plane_icp && plane_icp["max_hessian_condition_number"]) {
        plane_options.max_hessian_condition_number =
            plane_icp["max_hessian_condition_number"].as<double>();
    }
    if (plane_icp && plane_icp["max_translation_correction"]) {
        plane_options.max_translation_correction =
            plane_icp["max_translation_correction"].as<double>();
    }
    if (plane_icp && plane_icp["max_rotation_correction_deg"]) {
        plane_options.max_rotation_correction_deg =
            plane_icp["max_rotation_correction_deg"].as<double>();
    }
    // 粗匹配后端的误差分布可能不同，覆盖参数仅作用于所选后端。
    const YAML::Node backend_plane_icp =
        backend_relocalization ? backend_relocalization["plane_icp"]
                               : YAML::Node();
    if (backend_plane_icp &&
        backend_plane_icp["coarse_max_correspondence_distance"]) {
        plane_options.coarse_max_correspondence_distance =
            backend_plane_icp["coarse_max_correspondence_distance"]
                .as<double>();
    }
    if (backend_plane_icp && backend_plane_icp["max_rmse"]) {
        plane_options.max_rmse =
            backend_plane_icp["max_rmse"].as<double>();
    }
    if (backend_plane_icp && backend_plane_icp["coarse_max_iterations"]) {
        plane_options.coarse_max_iterations =
            backend_plane_icp["coarse_max_iterations"].as<int>();
    }
    if (backend_plane_icp && backend_plane_icp["fine_max_iterations"]) {
        plane_options.fine_max_iterations =
            backend_plane_icp["fine_max_iterations"].as<int>();
    }
    if (backend_plane_icp &&
        backend_plane_icp["max_translation_correction"]) {
        plane_options.max_translation_correction =
            backend_plane_icp["max_translation_correction"].as<double>();
    }
    // 阶段 4：校验参数并补齐定位选项。
    std::string plane_options_error;
    if (!PointToPlaneRegistration::ValidateOptions(
            plane_options, &plane_options_error)) {
        LOG(ERROR) << "event=LOC_PLANE_ICP_CONFIG_INVALID 平面 ICP 配置无效 detail=" << plane_options_error;
        return false;
    }
    if (options_.relocalization_bounds_margin_ < 0.0 ||
        options_.relocalization_nearest_neighbor_distance_ <= 0.0 ||
        options_.relocalization_min_inside_xy_ratio_ < 0.0 ||
        options_.relocalization_min_inside_xy_ratio_ > 1.0 ||
        !std::isfinite(options_.relocalization_min_overlap_ratio_) ||
        options_.relocalization_min_overlap_ratio_ < 0.0 ||
        options_.relocalization_min_overlap_ratio_ > 1.0 ||
        !std::isfinite(options_.relocalization_precheck_min_overlap_ratio_) ||
        options_.relocalization_precheck_min_overlap_ratio_ < 0.0 ||
        options_.relocalization_precheck_min_overlap_ratio_ > 1.0 ||
        options_.relocalization_precheck_min_overlap_ratio_ >
            options_.relocalization_min_overlap_ratio_ ||
        options_.relocalization_min_gravity_alignment_cos_ < -1.0 ||
        options_.relocalization_min_gravity_alignment_cos_ > 1.0 ||
        options_.relocalization_map_consistency_max_points_ <= 0 ||
        options_.relocalization_precheck_max_points_ <= 0 ||
        options_.relocalization_validation_workers_ <= 0 ||
        options_.relocalization_max_refinement_candidates_ <= 0 ||
        options_.relocalization_max_refinement_candidates_ > 8 ||
        !std::isfinite(options_.relocalization_refinement_time_budget_ms_) ||
        options_.relocalization_refinement_time_budget_ms_ <= 0.0 ||
        !std::isfinite(options_.relocalization_candidate_separation_m_) ||
        options_.relocalization_candidate_separation_m_ <= 0.0 ||
        !std::isfinite(options_.relocalization_candidate_separation_deg_) ||
        options_.relocalization_candidate_separation_deg_ <= 0.0 ||
        options_.relocalization_confirmation_count_ < 2 ||
        !std::isfinite(options_.relocalization_confirmation_max_translation_) ||
        options_.relocalization_confirmation_max_translation_ < 0.0 ||
        !std::isfinite(options_.relocalization_confirmation_max_rotation_deg_) ||
        options_.relocalization_confirmation_max_rotation_deg_ < 0.0 ||
        !std::isfinite(options_.relocalization_confirmation_max_interval_) ||
        options_.relocalization_confirmation_max_interval_ <= 0.0) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID 重定位地图一致性配置无效";
        return false;
    }

    LOG(INFO) << "event=LOC_MAP_CONSISTENCY_CONFIG 地图一致性检查配置"
              << " fresh_retrieval_confirmation_required=1"
              << " regional_validation=" << options_.regional_validation_
              << " motion_validation=" << options_.motion_validation_
              << " reject_ambiguous=" << options_.relocalization_reject_ambiguous_
              << " max_refinement_candidates=" << options_.relocalization_max_refinement_candidates_
              << " refinement_time_budget_ms=" << options_.relocalization_refinement_time_budget_ms_
              << " confirmation_window_sec=" << options_.relocalization_confirmation_max_interval_
              << " map_consistency_enabled=" << options_.enable_relocalization_map_consistency_
              << " tracking_map_overlap_check_enabled=" << options_.tracking_map_overlap_check_enabled_
              << " relocalization_map_overlap_check_enabled=1"
              << " map_min_overlap=" << options_.relocalization_min_overlap_ratio_
              << " map_precheck_min_overlap=" << options_.relocalization_precheck_min_overlap_ratio_
              << std::setprecision(17)
              << " tracking_map_max_gravity_angle_deg=" << options_.tracking_map_max_gravity_angle_deg_
              << " tracking_map_min_gravity_cos=" << options_.tracking_map_min_gravity_alignment_cos_
              << " initialization_map_min_gravity_cos=" << options_.relocalization_min_gravity_alignment_cos_
              << " relocalization_map_min_gravity_cos=" << options_.relocalization_min_gravity_alignment_cos_;

    // options_.filter_z_min_ = yaml.GetValue<double>("lidar_loc", "filter_z_min");
    // options_.filter_z_max_ = yaml.GetValue<double>("lidar_loc", "filter_z_max");
    // options_.filter_intensity_min_ = yaml.GetValue<double>("lidar_loc", "filter_intensity_min");
    // options_.filter_intensity_max_ = yaml.GetValue<double>("lidar_loc", "filter_intensity_max");
    options_.lidar_loc_odom_th_ = yaml.GetValue<double>("lidar_loc", "lidar_loc_odom_th");

    options_.init_with_fp_ = yaml.GetValue<bool>("lidar_loc", "init_with_fp");
    options_.enable_parking_static_ = yaml.GetValue<bool>("lidar_loc", "enable_parking_static");
    options_.enable_icp_adjust_ = yaml.GetValue<bool>("lidar_loc", "enable_icp_adjust");
    options_.with_height_ = yaml.GetValue<bool>("loop_closing", "with_height");
    options_.try_self_extrap_ = yaml.GetValue<bool>("lidar_loc", "try_self_extrap");

    lidar_loc::grid_search_angle_step = yaml.GetValue<double>("lidar_loc", "grid_search_angle_step");
    lidar_loc::grid_search_angle_range = yaml.GetValue<double>("lidar_loc", "grid_search_angle_range");

    LOG(INFO) << "event=LOC_MATCH_THRESHOLDS 匹配置信度阈值 min init confidence: " << options_.min_init_confidence_
              << ", min tracking confidence: " << options_.min_tracking_confidence_;

    // 阶段 5：加载地图并准备匹配目标。
    std::string map_policy = yaml.GetValue<std::string>("maps", "dyn_cloud_policy");
    if (map_policy == "short") {
        options_.map_option_.policy_ = TiledMap::DynamicCloudPolicy::SHORT;
    } else if (map_policy == "long") {
        options_.map_option_.policy_ = TiledMap::DynamicCloudPolicy::LONG;
    } else if (map_policy == "persistent") {
        options_.map_option_.policy_ = TiledMap::DynamicCloudPolicy::PERSISTENT;
    }

    options_.map_option_.delete_when_unload_ = yaml.GetValue<bool>("maps", "delete_when_unload");
    options_.map_option_.load_dyn_cloud_ = yaml.GetValue<bool>("maps", "load_dyn_cloud");
    options_.map_option_.save_dyn_when_quit_ = yaml.GetValue<bool>("maps", "save_dyn_when_quit");
    options_.map_option_.save_dyn_when_unload_ = yaml.GetValue<bool>("maps", "save_dyn_when_unload");

    if (worker_mode_) {
        options_.map_option_.save_dyn_when_quit_ = false;
        options_.map_option_.save_dyn_when_unload_ = false;
        options_.map_option_.delete_when_unload_ = false;
        options_.relocalization_debug_dir_.clear();
    }
    map_ = std::make_shared<TiledMap>(options_.map_option_);
    std::future<bool> worker_validation;
    try {
        if (!map_->LoadMapIndex(options_.runtime_dtc != nullptr)) return map_failed();
        if (options_.enable_relocalization_map_consistency_ || options_.runtime_dtc) {
            if (worker_mode_) {
                // 全局点云索引和检索库各自只读地图文件，完成两项初始化才通知父进程。
                worker_validation = std::async(std::launch::async | std::launch::deferred,
                                                [this] { return BuildRelocalizationMapCache(); });
            } else if (!BuildRelocalizationMapCache()) {
                return map_failed();
            }
        }
    } catch (const std::exception& error) {
        LOG(ERROR) << "event=MAP_INDEX_LOAD_FAILED 地图加载或索引建立失败 detail=" << error.what();
        return map_failed();
    }

    try {
        const auto fps = map_->GetAllFP();
        if (!fps.empty()) {
            map_->LoadOnPose(fps.front().pose_);
            // 起点只是候选，局部平面目标不足时仍允许从其他候选初始化。
            if (!worker_mode_ || options_.relocalization_refinement_backend_ != "plane_icp")
                UpdateGlobalMap();
        }
    } catch (const std::exception& error) {
        LOG(ERROR) << "event=MAP_INDEX_LOAD_FAILED 地图初始目标构建异常 detail=" << error.what();
        return map_failed();
    }

    // 阶段 6：初始化全局重定位后端。
    if (relocalization_backend_name_ == "btc") {
        global_relocalizer_ = std::make_unique<BtcRelocalizer>();
    } else if (relocalization_backend_name_ == "solid") {
        global_relocalizer_ = std::make_unique<SolidRelocalizer>();
    } else if (relocalization_backend_name_ == "solid_kiss") {
        global_relocalizer_ = std::make_unique<SolidRelocalizer>();
    } else {
        LOG(ERROR) << "event=LOC_RELOCALIZER_UNSUPPORTED 不支持的全局重定位后端 backend="
                   << relocalization_backend_name_;
        return false;
    }
    if (!global_relocalizer_->Init(
            config_path, options_.map_option_.map_path_, ReadLidarToImu(root))) {
        if (export_options.normalize_start_ground_z) {
            LOG(ERROR) << "event=LOC_DATABASE_FRAME_INVALID 归一化地图要求坐标系一致的 "
                       << relocalization_backend_name_ << " 重定位数据库";
            return global_relocalizer_->MapLoadFailed() ? map_failed() : false;
        }
        LOG(WARNING) << relocalization_backend_name_
                     << " 重定位不可用，继续启用 NDT 定位";
    }

    if (worker_validation.valid() && !worker_validation.get()) return map_failed();
    if (worker_mode_) return global_relocalizer_->IsReady();
    if (threading::DualCoreTracking()) {
        // 保留启动时的数据库和坐标系检查，但不在常驻进程中保留检索线程池。
        remote_ready_ = global_relocalizer_->IsReady();
        worker_config_ = config_path;
        global_relocalizer_.reset();
    }

    // 阶段 7：加入恢复位姿并启动地图线程。
    // 存在恢复位姿时读入。
    if (PathExists(options_.recover_pose_path_)) {
        std::ifstream fin(options_.recover_pose_path_);
        double data[7] = {0, 0, 0, 0, 0, 0, 1};
        for (int i = 0; i < 7; ++i) {
            fin >> data[i];
        }

        SE3 pose(Quatd(data[6], data[3], data[4], data[5]), Vec3d(data[0], data[1], data[2]));
        FunctionalPoint fp_recover;
        fp_recover.name_ = "recover";
        fp_recover.pose_ = pose;
        map_->AddFP(fp_recover);
    }

    // 仅在配置归档目录时启用取证；取证初始化失败不改变定位结果。
    try {
        const auto capture_options = diagnostics::MatchFailureRecorder::Options::FromYaml(
            root["diagnostics"] ? root["diagnostics"]["match_failure_capture"] : YAML::Node());
        const char* directory = std::getenv("SANY_MATCH_FAILURE_DIR");
        if (capture_options.enabled && directory && *directory && relocalization_static_map_) {
            diagnostics::MatchFailureRecorder::Context context;
            context.directory = directory;
            context.config_path = std::filesystem::absolute(config_path).string();
            context.config_snapshot = YAML::Dump(root);
            context.run_dir = std::filesystem::path(context.config_path).parent_path().string();
            context.map_path = (std::filesystem::absolute(options_.map_option_.map_path_) / "global.pcd").string();
            context.build_commit = diagnostics::kDiagnosticRevision;
            context.build_dirty = diagnostics::kDiagnosticDirty;
            context.build_utc = diagnostics::kDiagnosticBuiltAt;
            for (unsigned k = 0; k < 3; ++k) {
                context.map_min[k] = relocalization_map_min_[k];
                context.map_max[k] = relocalization_map_max_[k];
            }
            match_failure_recorder_ = std::make_unique<diagnostics::MatchFailureRecorder>(
                capture_options, std::move(context), EvidenceCloud(relocalization_static_map_));
            if (!match_failure_recorder_->Start())
                LOG(WARNING) << "MATCH_FAILURE_CAPTURE event=MATCH_CAPTURE_UNAVAILABLE 匹配失败采集不可用，继续定位";
        } else if (capture_options.enabled) {
            LOG(WARNING) << "MATCH_FAILURE_CAPTURE event=MATCH_CAPTURE_DISABLED 未指定归档根目录或验证地图不可用，采集已禁用";
        }
    } catch (const std::exception& error) {
        LOG(ERROR) << "MATCH_FAILURE_CAPTURE event=MATCH_CAPTURE_INIT_FAILED 匹配失败采集初始化失败 detail=" << error.what();
    }

    try {
        using Recorder = diagnostics::MatchFailureRecorder;
        const auto node = root["diagnostics"] ? root["diagnostics"]["overlap_observation_capture"] : YAML::Node();
        auto capture_options = Recorder::Options::FromYaml(node);
        if (!node || !node["enabled"]) capture_options.enabled = true;
        if (!node || !node["disk_mb"]) capture_options.disk_mb = 256;
        if (!node || !node["write_mb_per_second"]) capture_options.write_mb_per_second = 2;
        capture_options.Validate();
        const char* directory = std::getenv("SANY_MATCH_FAILURE_DIR");
        if (capture_options.enabled && directory && *directory && relocalization_static_map_) {
            Recorder::Context context;
            context.directory = (std::filesystem::path(directory).parent_path() / "overlap_observations").string();
            context.overlap_observation = true;
            context.config_path = std::filesystem::absolute(config_path).string();
            context.config_snapshot = YAML::Dump(root);
            context.run_dir = std::filesystem::path(context.config_path).parent_path().string();
            context.map_path = (std::filesystem::absolute(options_.map_option_.map_path_) / "global.pcd").string();
            context.build_commit = diagnostics::kDiagnosticRevision;
            context.build_dirty = diagnostics::kDiagnosticDirty;
            context.build_utc = diagnostics::kDiagnosticBuiltAt;
            for (unsigned k = 0; k < 3; ++k) {
                context.map_min[k] = relocalization_map_min_[k];
                context.map_max[k] = relocalization_map_max_[k];
            }
            overlap_observation_recorder_ = std::make_unique<Recorder>(capture_options, std::move(context), EvidenceCloud(relocalization_static_map_));
            if (!overlap_observation_recorder_->Start())
                LOG(WARNING) << "event=OVERLAP_OBSERVATION_UNAVAILABLE 低重合率观察采集不可用，继续定位";
        } else if (capture_options.enabled) {
            LOG(WARNING) << "event=OVERLAP_OBSERVATION_UNAVAILABLE 缺少归档目录或验证地图，低重合率观察采集不可用";
        }
    } catch (const std::exception& error) {
        LOG(WARNING) << "event=OVERLAP_OBSERVATION_INIT_FAILED 低重合率观察采集初始化失败 detail=" << error.what();
    }

    update_map_thread_ = std::thread([this]() { LidarLoc::UpdateMapThread(); });

    return true;
}

ImplementEchoFrame LidarLoc::CaptureImplementFrame(const LaserMapping& lio, const NavState& state) {
    ImplementEchoFrame f;
    f.scan_interval = lo::lidar_time_interval;
    f.integration_reset_generation = lio.GetIntegrationResetGeneration();
    // This transform is valid only after LIO initialization. Bind it to this scan.
    f.body_rotation = lio.GetInitialLidarRotation().matrix().cast<float>();
    f.stamp = state.timestamp_;
    f.health_generation = lio_health_generation_.load();
    f.healthy = state.pose_is_ok_ && state.lidar_odom_reliable_ && lio.IsTrackingHealthy() &&
                std::abs(f.stamp - lio.GetLastFrameEndTime()) < 1e-4;
    f.recovery = recovery_stream_.Push(f.stamp, state.GetPose(), f.health_generation, f.healthy);
    if (!implement_filter_.Enabled()) return f;
    if (ImplementAnglesEnabled()) f.inputs = implement_inputs_.At(f.stamp);
    const SE3 imu_from_lidar(Quatd(lio.GetLidarToImuRotation()).normalized(), lio.GetLidarToImuTranslation());
    f.lo_pose = (state.GetPose() * imu_from_lidar).matrix();
    return f;
}

bool LidarLoc::ProcessCloud(CloudPtr cloud_input, const ImplementEchoFrame& echo_frame,
                            std::size_t degraded_ndt_limit) {
    frame_profiling_ = FrameProfiling{};
    {
        UL lock_res(result_mutex_);
        localization_result_.transient_match_rejection_ = false;
    }
    current_match_started_steady_ns_ = std::chrono::duration_cast<std::chrono::nanoseconds>(
        std::chrono::steady_clock::now().time_since_epoch()).count();
    // 阶段 1：检查定位点云。
    assert(cloud_input != nullptr);

    if (cloud_input->empty() || cloud_input->size() < 50) {
        implement_filter_.Reset();
        if (match_failure_recorder_) match_failure_recorder_->ObserveTracking(false);
        LOG(WARNING) << "event=LOC_INPUT_INVALID 定位输入点云为空或无效 size=" << cloud_input->size();
        return false;
    }

    // CloudPtr cloud(new PointCloudType);
    // pcl::VoxelGrid<PointType> voxel;

    // float sz = 0.1;
    // voxel.setLeafSize(sz, sz, sz);
    // voxel.setInputCloud(cloud_input);
    // voxel.filter(*cloud);

    // 阶段 2：准备帧统计并运行匹配。
    const bool profiling_enabled = profiling::ComputeProfilingEnabled();
    const bool was_initialized = loc_inited_;
    profiling::Stopwatch outer_profile_timer(profiling_enabled);
    current_scan_ = cloud_input;
    const double previous_match_stamp = localization_result_.lidar_match_stamp_;
    Align(cloud_input, echo_frame, degraded_ndt_limit);
    // 静止保持、等待初始化等未匹配路径不能视为连续匹配成功。
    if (match_failure_recorder_ && localization_result_.lidar_match_stamp_ <= previous_match_stamp)
        match_failure_recorder_->ObserveTracking(false);
    // 阶段 3：记录耗时并结束处理。
    if (profiling_enabled) {
        const profiling::TimingSample outer_timing = outer_profile_timer.Stop();
        const MatchStats match_stats = GetLastMatchStats();
        LOG(INFO) << std::fixed << std::setprecision(6) << "COMPUTE_BENCH_FRAME module=lidar_loc"
                  << " phase=" << (was_initialized ? "tracking" : "initialization")
                  << " frame_id=" << cloud_input->header.stamp
                  << " timestamp_s=" << current_timestamp_
                  << " input_points=" << cloud_input->size()
                  << " ndt_calls=" << frame_profiling_.ndt_calls
                  << " ndt_input_points=" << frame_profiling_.ndt_input_points
                  << " ndt_point_limit=" << frame_profiling_.ndt_point_limit
                  << " ndt_retry=" << frame_profiling_.ndt_retry
                  << " ndt_iterations=" << match_stats.iterations
                  << " confidence=" << match_stats.confidence
                  << " success=" << match_stats.success
                  << " active_map_chunks=" << match_stats.active_map_chunks
                  << " relocalization_attempted=" << match_stats.relocalization_attempted
                  << " relocalization_search_ms=" << match_stats.relocalization_search_time_ms
                  << ' ' << profiling::FormatTimingSample("assign_pose", frame_profiling_.assign_pose)
                  << ' ' << profiling::FormatTimingSample("map_load", frame_profiling_.map_load)
                  << ' ' << profiling::FormatTimingSample("implement", frame_profiling_.implement_filter)
                  << ' ' << profiling::FormatTimingSample("ndt_align", frame_profiling_.ndt_align)
                  << ' ' << profiling::FormatTimingSample("icp_adjust", frame_profiling_.icp_adjust)
                  << ' ' << profiling::FormatTimingSample("state_update", frame_profiling_.state_update)
                  << ' ' << profiling::FormatTimingSample("dynamic_map", frame_profiling_.dynamic_map)
                  << ' ' << profiling::FormatTimingSample("recover_pose_io", frame_profiling_.recover_pose_io)
                  << ' ' << profiling::FormatTimingSample("relocalization_poll", frame_profiling_.relocalization_poll)
                  << ' ' << profiling::FormatTimingSample("outer", outer_timing);
    }
    return true;
}

NavState LidarLoc::GetState() {
    UL lock_res(result_mutex_);
    NavState ns;
    ns.SetPose(current_abs_pose_);
    ns.timestamp_ = current_timestamp_;
    ns.confidence_ = current_score_;

    UL lock(lo_pose_mutex_);
    if (!lo_pose_queue_.empty()) {
        auto s = lo_pose_queue_.back();
        ns.SetVel(s.GetVel());
    }

    return ns;
}

LidarLoc::MatchStats LidarLoc::GetLastMatchStats() const {
    MatchStats stats = last_match_stats_;
    stats.active_map_chunks = map_ ? map_->NumActiveChunks() : 0;
    return stats;
}

bool LidarLoc::ProcessDR(const NavState& state) {
    // 未初始化成功的数据不接收
    if (!state.pose_is_ok_) {
        return false;
    }

    // 检查 DR 时间顺序。
    UL lock(dr_pose_mutex_);
    if (!dr_pose_queue_.empty()) {
        const double last_stamp = dr_pose_queue_.back().timestamp_;
        if (state.timestamp_ < last_stamp) {
            return false;
        }
    }

    dr_pose_queue_.emplace_back(state);
    while (dr_pose_queue_.size() >= 1000) {
        dr_pose_queue_.pop_front();
    }

    return true;
}

bool LidarLoc::ProcessLO(const NavState& state) {
    // 理论上相对定位是按时间顺序到达的
    UL lock(lo_pose_mutex_);
    if (!lo_pose_queue_.empty()) {
        const double last_stamp = lo_pose_queue_.back().timestamp_;
        if (state.timestamp_ < last_stamp) {
            LOG(WARNING) << "当前相对定位的结果的时间戳应当比上一个时间戳数值大，实际相减得"
                         << state.timestamp_ - last_stamp;
            return false;
        }
    }

    lo_pose_queue_.emplace_back(state);
    const bool confirmation_healthy = state.pose_is_ok_ && state.lidar_odom_reliable_ &&
                                      state.GetPose().matrix().allFinite();
    ObserveLioHealth(confirmation_healthy);

    while (lo_pose_queue_.size() >= 50) {
        lo_pose_queue_.pop_front();
    }

    if (state.lidar_odom_reliable_ == false) {
        lo_reliable_ = false;
        lo_reliable_cnt_ = 10;
    } else {
        if (state.lidar_odom_reliable_ && lo_reliable_cnt_ > 0) {
            lo_reliable_cnt_--;
        }

        if (lo_reliable_cnt_ == 0) {
            lo_reliable_ = true;
        }
    }

    return true;
}

bool LidarLoc::YawSearch(SE3& pose, double& confidence, CloudPtr input, CloudPtr output) {
    SE3 init_pose = pose;
    auto RPYXYZ = math::SE3ToRollPitchYaw(init_pose);
    double init_yaw = RPYXYZ.yaw;

    confidence = 0;
    bool yaw_search_success = false;

    int step = lidar_loc::grid_search_angle_step;
    double radius = lidar_loc::grid_search_angle_range * constant::kDEG2RAD;
    double angle_search_step = 2 * radius / step;

    std::vector<double> searched_yaw;
    std::vector<double> scores(step);
    std::vector<int> index;
    std::vector<SE3> pose_opti(step);

    for (int i = 0; i < step; ++i) {
        double search_yaw = init_yaw + i * angle_search_step - radius;
        searched_yaw.emplace_back(search_yaw);
        index.emplace_back(i);
    }

    LOG(INFO) << "event=LOC_INIT_SEARCH 初始化搜索 init yaw: " << init_yaw << ", p: " << RPYXYZ.pitch << ", ro: " << RPYXYZ.roll << ", 搜索范围从 "
              << searched_yaw.front() << " 到 " << searched_yaw.back();

    // 粗分辨率
    std::for_each(index.begin(), index.end(), [&](int i) {
        double fitness_score = 0;
        RPYXYZ.yaw = searched_yaw[i];
        SE3 pose_esti = math::XYZRPYToSE3(RPYXYZ);

        Localize(pose_esti, fitness_score, input, output, true);

        scores[i] = fitness_score;
        pose_opti[i] = pose_esti;
    });

    // 选择最高分候选。
    auto best_score_idx = std::max_element(scores.begin(), scores.end()) - scores.begin();
    confidence = scores.at(best_score_idx);
    pose = pose_opti.at(best_score_idx);

    // 高分辨率
    if (confidence > options_.min_init_confidence_) {
        Localize(pose, confidence, input, output, false);
    }

    if (confidence > options_.min_init_confidence_) {
        LOG(INFO) << "event=LOC_INIT_MATCH_ACCEPTED 初始化匹配成功 score: " << confidence << ", th=" << options_.min_init_confidence_;
        Eigen::Vector3d suc_translation = pose.translation();
        Eigen::Matrix3d suc_rotation_matrix = pose.rotationMatrix();
        double suc_x = suc_translation.x();
        double suc_y = suc_translation.y();
        double suc_yaw = atan2(suc_rotation_matrix(1, 0), suc_rotation_matrix(0, 0));
        LOG(INFO) << "event=LOC_INIT_SUCCESS 定位初始化成功 pose: " << suc_x << ", " << suc_y << ", " << suc_yaw
                  << ", conf: " << confidence;
        yaw_search_success = true;
    }

    return yaw_search_success;
}

bool LidarLoc::InitWithFP(CloudPtr input, const SE3& fp_pose) {
    overlap_observer_.ResetContinuity();
    assert(input != nullptr && !input->empty());

    // 使用功能点的位置进行定位初始化
    double fitness_score = 0;
    SE3 pose_esti = fp_pose;
    CloudPtr output_cloud(new PointCloudType);
    // loc_inited_ = YawSearch(pose_esti, fitness_score, input, output_cloud);
    loc_inited_ = Localize(pose_esti, fitness_score, input, output_cloud);
    if (loc_inited_ && recovery_evidence_.Compare(current_timestamp_, lio_health_generation_.load(),
                                                  pose_esti).conflict()) {
        loc_inited_ = false;
        last_match_stats_.success = false;
        last_match_stats_.relocalization_reason = "lio_motion_conflict";
        pending_relocalization_ = PendingRelocalization{};
        relocalization_hypotheses_.clear();
    }
    if (loc_inited_ && !ValidateRelocalizationMapConsistency(input, pose_esti)) {
        overlap_observer_.ResetContinuity();
        loc_inited_ = false;
        last_match_stats_.success = false;
    }

    if (loc_inited_) {
        relocalization_channel_.reset();
        evidence_ever_localized_ = true;
        if (match_failure_recorder_) match_failure_recorder_->ObserveTracking(true);
        current_timestamp_ = math::ToSec(input->header.stamp);
        localization_result_.confidence_ = fitness_score;
        current_abs_pose_ = pose_esti;
        localization_result_.pose_ = pose_esti;
        localization_result_.timestamp_ = current_timestamp_;
        localization_result_.lidar_match_stamp_ = current_timestamp_;
        localization_result_.lidar_match_started_steady_ns_ = current_match_started_steady_ns_;
        localization_result_.lidar_loc_valid_ = true;
        localization_result_.status_ = LocalizationStatus::GOOD;

        last_abs_pose_set_ = true;
        last_abs_pose_ = pose_esti;

        current_score_ = fitness_score;
        LOG(INFO) << "event=LOC_INIT_SCORE 初始化匹配评分 fitness_score: " << fitness_score << ", global_pose: " << fp_pose.translation().transpose();
        LOG(INFO) << "event=LOC_INIT_POSE 定位初始位姿 pose: " << last_abs_pose_.translation().transpose();
        map_height_ = fp_pose.translation()[2];

        if (current_lo_pose_set_) {
            // 设置上一次的相对定位结果
            last_lo_pose_ = current_lo_pose_;
            last_lo_pose_set_ = true;

            last_dr_pose_ = current_dr_pose_;
            last_dr_pose_set_ = true;
        }

        //  定位成功，则清空失败记录
        fp_init_fail_pose_vec_.clear();
    } else {
        auto evidence = MakeFailureEvidence(input, last_match_stats_,
            diagnostics::MatchFailureRecorder::Stage::kSeedRegistration,
            last_match_stats_.map_consistency_evaluated ? last_match_stats_.map_rejection_reason : last_match_stats_.registration_reason,
            options_.relocalization_map_consistency_max_points_, options_.relocalization_min_overlap_ratio_);
        evidence.candidate_available = true;
        evidence.pose_available = {{true, last_match_stats_.registration_pose_available,
                                   last_match_stats_.map_consistency_evaluated}};
        evidence.guess = EvidencePose(fp_pose);
        evidence.ndt = evidence.check = EvidencePose(pose_esti);
        const bool snapshot_admitted = RecordFailureEvidence(input,evidence);
        // 添加失败历史记录
        LOG(INFO) << "event=LOC_INIT_MATCH_FAILED 初始化匹配失败 score: " << fitness_score
                  << " rejection_reason=" << evidence.rejection_reason.data()
                  << " registration_reason=" << last_match_stats_.registration_reason
                  << " sensor_stamp_ns=" << evidence.sensor_stamp_ns
                  << " min_confidence=" << last_match_stats_.min_confidence
                  << " ndt_metrics_available=" << last_match_stats_.ndt_metrics_available
                  << " ndt_converged=" << last_match_stats_.ndt_converged
                  << " ndt_numerical_failure=" << last_match_stats_.ndt_numerical_failure
                  << " ndt_max_iterations=" << last_match_stats_.ndt_max_iterations
                  << " ndt_epsilon=" << last_match_stats_.ndt_epsilon
                  << " ndt_budget_exhausted=" << last_match_stats_.NdtBudgetExhausted()
                  << " map_overlap_check_enabled=1"
                  << " iterations=" << last_match_stats_.iterations
                  << " ndt_transform_finite=" << last_match_stats_.ndt_transform_finite
                  << " ndt_confidence_finite=" << last_match_stats_.ndt_confidence_finite
                  << " snapshot_recorder_present=" << bool(match_failure_recorder_)
                  << " snapshot_capture_admitted=" << snapshot_admitted;
        fp_init_fail_pose_vec_.emplace_back(fp_pose);
        fp_last_tried_time_ = 1e-6 * static_cast<double>(input->header.stamp);
    }
    return loc_inited_;
}

diagnostics::MatchFailureRecorder::Frame LidarLoc::MakeFailureEvidence(
    const CloudPtr& input, const MatchStats& stats,
    diagnostics::MatchFailureRecorder::Stage stage, const char* detail,
    std::size_t maximum_points, double minimum_overlap) const {
    using Recorder = diagnostics::MatchFailureRecorder;
    Recorder::Frame frame;
    frame.sensor_stamp_ns = static_cast<std::int64_t>(std::llround(current_timestamp_ * 1e9));
    frame.phase = evidence_ever_localized_ ? Recorder::Phase::kGlobalRelocalization : Recorder::Phase::kStartup;
    frame.stage = stage;
    std::snprintf(frame.rejection_reason.data(),frame.rejection_reason.size(),"%s",detail ? detail : "unknown");
    frame.pose_available = {{false,false,false}};
    frame.candidate_available = false;
    frame.evaluated = stats.map_consistency_evaluated;
    const auto maximum = std::max<std::size_t>(1,maximum_points);
    frame.validation_stride = std::max<std::size_t>(1,(input->size()+maximum-1)/maximum);
    frame.validation_points = stats.map_consistency_points;
    frame.overlap = stats.map_overlap_ratio;
    frame.overlap_check_enabled = true;  // 本工厂仅用于初始化和全局重定位。
    frame.inside_xy = stats.map_inside_xy_ratio;
    frame.inside_xyz = stats.map_inside_xyz_ratio;
    frame.gravity_cos = stats.map_gravity_alignment_cos;
    frame.min_overlap = minimum_overlap;
    frame.min_inside_xy = options_.relocalization_min_inside_xy_ratio_;
    frame.min_gravity_cos = stats.map_min_gravity_alignment_cos;
    frame.nearest_neighbor_distance_m = options_.relocalization_nearest_neighbor_distance_;
    frame.bounds_margin_m = options_.relocalization_bounds_margin_;
    frame.confidence = stats.confidence;
    frame.min_confidence = options_.min_init_confidence_;
    frame.iterations = stats.iterations;
    frame.ndt_metrics_available = stats.ndt_metrics_available;
    frame.ndt_converged = stats.ndt_converged;
    frame.ndt_numerical_failure = stats.ndt_numerical_failure;
    frame.ndt_transform_finite = stats.ndt_transform_finite;
    frame.ndt_confidence_finite = stats.ndt_confidence_finite;
    frame.ndt_max_iterations = stats.ndt_max_iterations;
    frame.ndt_epsilon = stats.ndt_epsilon;
    if (stats.ndt_metrics_available) frame.min_confidence = stats.min_confidence;
    if (frame.evaluated) {
        frame.reason = frame.inside_xy < frame.min_inside_xy ? Recorder::Reason::kBounds :
            frame.overlap_check_enabled && frame.overlap < frame.min_overlap ? Recorder::Reason::kOverlap : Recorder::Reason::kGravity;
    } else frame.reason = stage == Recorder::Stage::kSearch ? Recorder::Reason::kSearch :
        stage == Recorder::Stage::kUnavailable ? Recorder::Reason::kUnavailable : Recorder::Reason::kRegistration;
    return frame;
}

bool LidarLoc::RecordFailureEvidence(const CloudPtr& input,
                                    const diagnostics::MatchFailureRecorder::Frame& frame) {
    if (worker_mode_) {
        worker_evidence_ = frame;
        worker_has_evidence_ = true;
        return true;
    }
    if (!match_failure_recorder_) return false;
    // 同一初始化调用中功能点可能已成功，后续全局检索失败不应记为失锁。
    if (loc_inited_ && frame.phase != diagnostics::MatchFailureRecorder::Phase::kTracking) return false;
    match_failure_recorder_->ObserveTracking(false);
    return match_failure_recorder_->Capture(EvidenceCloud(input),frame);
}

bool LidarLoc::BuildRelocalizationMapCache() {
    const auto begin = std::chrono::steady_clock::now();
    const std::filesystem::path global_map_path =
        std::filesystem::path(options_.map_option_.map_path_) / "global.pcd";
    CloudPtr static_map(new PointCloudType);
    if (pcl::io::loadPCDFile(global_map_path.string(), *static_map) != 0 ||
        static_map->empty()) {
        LOG(ERROR) << "event=LOC_VALIDATION_MAP_FAILED 重定位验证地图加载失败 path=" << global_map_path;
        return false;
    }

    Vec3d minimum = Vec3d::Constant(std::numeric_limits<double>::infinity());
    Vec3d maximum = Vec3d::Constant(-std::numeric_limits<double>::infinity());
    for (const auto& point : static_map->points) {
        if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z)) continue;
        if (options_.runtime_dtc && !map_->ExpectStaticPoint(Vec2f(point.x, point.y))) {
            LOG(ERROR) << "event=LOC_VALIDATION_MAP_FAILED 全局地图坐标超出分块范围";
            return false;
        }
        const Vec3d position(point.x, point.y, point.z);
        minimum = minimum.cwiseMin(position);
        maximum = maximum.cwiseMax(position);
    }
    if (!minimum.allFinite() || !maximum.allFinite()) {
        LOG(ERROR) << "event=LOC_VALIDATION_MAP_EMPTY 重定位验证地图没有有限点 path=" << global_map_path;
        return false;
    }

    if (!options_.enable_relocalization_map_consistency_) return true;
    std::vector<std::unique_ptr<pcl::KdTreeFLANN<PointType>>> kdtrees;
    const int count = options_.relocalization_validation_workers_;
    kdtrees.reserve(static_cast<std::size_t>(count));
    const auto build = [&static_map] {
        auto tree = std::make_unique<pcl::KdTreeFLANN<PointType>>();
        tree->setInputCloud(static_map);
        return tree;
    };
    // 仅独立重定位进程并行建树，索引互不共享。父进程仍使用原来的串行初始化。
    if (worker_mode_ && count == 2) {
        auto second = std::async(std::launch::async | std::launch::deferred, build);
        kdtrees.push_back(build());
        kdtrees.push_back(second.get());
    } else {
        for (int i = 0; i < count; ++i) kdtrees.push_back(build());
    }

    relocalization_static_map_ = std::move(static_map);
    relocalization_map_min_ = minimum;
    relocalization_map_max_ = maximum;
    relocalization_kdtrees_ = std::move(kdtrees);
    const double elapsed_ms = std::chrono::duration<double, std::milli>(
                                  std::chrono::steady_clock::now() - begin)
                                  .count();
    LOG(INFO) << "event=LOC_VALIDATION_MAP_CACHED 重定位验证地图缓存完成 points="
              << relocalization_static_map_->size()
              << ", workers=" << relocalization_kdtrees_.size()
              << ", build_ms=" << elapsed_ms
              << ", path=" << global_map_path;
    return true;
}

void LidarLoc::RefreshRelocalizationConfirmation() {
    const auto generation = lio_health_generation_.load();
    const bool reset = confirmation_reset_requested_.exchange(false);
    const bool unhealthy = !lio_confirmation_healthy_.load() ||
        (pending_relocalization_.valid && pending_relocalization_.health_generation != generation);
    const bool expired = pending_relocalization_.valid &&
        current_timestamp_ - pending_relocalization_.created_timestamp > options_.relocalization_confirmation_max_interval_;
    if (reset || unhealthy || expired) {
        if (pending_relocalization_.valid) {
            LOG(INFO) << "event=LOC_RELOCALIZATION_CONFIRMATION_RESET 重定位确认窗口已清除 reason="
                      << (reset ? "external_reset" : unhealthy ? "lio_unhealthy" : "expired")
                      << " age_sec=" << current_timestamp_ - pending_relocalization_.created_timestamp
                      << " confirmations=" << pending_relocalization_.confirmation_count;
        }
        pending_relocalization_ = PendingRelocalization{};
        relocalization_hypotheses_.clear();
    }
    if (reset) last_relocalization_attempt_timestamp_ = -std::numeric_limits<double>::infinity();
    relocalization_hypotheses_.erase(std::remove_if(relocalization_hypotheses_.begin(), relocalization_hypotheses_.end(),
        [&](const auto& h) {
            return h.health_generation != generation ||
                current_timestamp_ - h.timestamp > options_.relocalization_confirmation_max_interval_;
        }), relocalization_hypotheses_.end());
}

bool LidarLoc::ConfirmRelocalization(const SE3& refined_pose, bool fresh_retrieval) {
    RefreshRelocalizationConfirmation();
    if (!fresh_retrieval || !lio_confirmation_healthy_.load() || !current_lo_pose_set_ ||
        !std::isfinite(current_timestamp_) || !refined_pose.matrix().allFinite()) return false;
    if (pending_relocalization_.valid && current_timestamp_ <= pending_relocalization_.timestamp) return false;
    const SE3 T_map_odom = refined_pose * current_lo_pose_.inverse();
    const SE3 delta = pending_relocalization_.valid ? pending_relocalization_.T_map_odom.inverse() * T_map_odom : SE3();
    const bool consistent = pending_relocalization_.valid &&
        delta.translation().norm() <= options_.relocalization_confirmation_max_translation_ &&
        delta.so3().log().norm() * 180.0 / M_PI <= options_.relocalization_confirmation_max_rotation_deg_;
    if (!consistent) {
        pending_relocalization_ = PendingRelocalization{};
        pending_relocalization_.created_timestamp = current_timestamp_;
    }
    pending_relocalization_.valid = true;
    pending_relocalization_.T_map_odom = T_map_odom;
    pending_relocalization_.pose = refined_pose;
    pending_relocalization_.timestamp = current_timestamp_;
    pending_relocalization_.health_generation = lio_health_generation_.load();
    ++pending_relocalization_.confirmation_count;
    return pending_relocalization_.confirmation_count >= options_.relocalization_confirmation_count_;
}

bool LidarLoc::RelocalizationReady() const {
    return remote_ready_ || (global_relocalizer_ && global_relocalizer_->IsReady());
}

bool LidarLoc::CommitRelocalization(const SE3& refined_pose, double refinement_score,
                                    MatchStats summary, double confirmation_interval) {
    // 阶段 6：提交接受的地图位姿。
    loc_inited_ = true;
    current_abs_pose_ = refined_pose;
    last_abs_pose_ = refined_pose;
    motion_history_.Reset();
    if (current_lo_pose_set_ && lio_confirmation_healthy_.load() && summary.map_consistency_passed) {
        recovery_odometry_.Anchor(current_timestamp_, refined_pose, lio_health_generation_.load());
    }
    // [loc-confirmation-commit]
    last_abs_pose_set_ = true;
    current_score_ = refinement_score;
    map_height_ = refined_pose.translation().z();
    localization_result_.timestamp_ = current_timestamp_;
    localization_result_.confidence_ = refinement_score;
    localization_result_.pose_ = refined_pose;
    localization_result_.lidar_match_stamp_ = current_timestamp_;
    localization_result_.lidar_match_started_steady_ns_ = current_match_started_steady_ns_;
    localization_result_.lidar_loc_valid_ = true;
    localization_result_.status_ = LocalizationStatus::GOOD;
    if (current_lo_pose_set_) {
        last_lo_pose_ = current_lo_pose_;
        last_lo_pose_set_ = true;
    }
    if (current_dr_pose_set_) {
        last_dr_pose_ = current_dr_pose_;
        last_dr_pose_set_ = true;
    }
    fp_init_fail_pose_vec_.clear();
    fp_last_tried_time_ = 0.0;
    match_fail_count_ = 0;
    initial_pose_set_ = false;
    summary.success = true;
    evidence_ever_localized_ = true;
    if (match_failure_recorder_) match_failure_recorder_->ObserveTracking(true);
    summary.relocalization_accepted = true;
    summary.relocalization_reason = "accepted";
    last_match_stats_ = summary;
    const int accepted_confirmation_count = summary.relocalization_confirmation_count;
    pending_relocalization_ = PendingRelocalization{};
    relocalization_hypotheses_.clear();
    if (global_relocalizer_) global_relocalizer_->ResetQuery();
    LOG(INFO) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
              << "] event=LOC_RELOCALIZATION_ACCEPTED 全局重定位已接受 candidate=" << summary.relocalization_candidate_id
              << ", query_frames=" << summary.relocalization_query_submap_size
              << ", confirmations=" << accepted_confirmation_count
              << ", confirmation_source=fresh_retrieval"
              << ", retrieval score=" << summary.relocalization_score
              << ", refinement_backend="
              << options_.relocalization_refinement_backend_
              << ", refinement_score=" << refinement_score
              << ", overlap=" << summary.map_overlap_ratio
              << ", interval=" << confirmation_interval
              << ", pose=" << current_abs_pose_.translation().transpose();
    std::ostringstream message;
    message << "全局重定位已接受，已请求重置 PGO: candidate="
            << summary.relocalization_candidate_id
            << ", confirmations=" << accepted_confirmation_count
            << ", retrieval_score=" << summary.relocalization_score
            << ", refinement_backend="
            << options_.relocalization_refinement_backend_
            << ", refinement_score=" << refinement_score
            << ", overlap=" << summary.map_overlap_ratio;
    debug_event::Emit(message.str());
    relocalization_event_active_ = false;
    return true;
}

bool LidarLoc::TryGlobalRelocalization(const CloudPtr& input) {
    overlap_observer_.ResetContinuity();
    RefreshRelocalizationConfirmation();
    // 阶段 1：取得待确认或新检索候选。
    if (relocalization_channel_ && (!lio_confirmation_healthy_.load() ||
            worker_generation_ != lio_health_generation_.load() || !current_lo_pose_set_)) {
        relocalization_channel_.reset();
    }
    if (!RelocalizationReady() || !current_lo_pose_set_) {
        auto evidence = MakeFailureEvidence(input, MatchStats{},
            diagnostics::MatchFailureRecorder::Stage::kUnavailable,
            !current_lo_pose_set_ ? "lio_pose_unavailable" : "global_backend_unavailable", 1,
            options_.relocalization_min_overlap_ratio_);
        evidence.refinement_backend = diagnostics::MatchFailureRecorder::Backend::kNone;
        RecordFailureEvidence(input,evidence);
        return false;
    }

    // 推进旧解只能提供竞争假设，不能代替另一扫描上的新检索。
    if (!std::isfinite(current_timestamp_) || current_timestamp_ <= last_relocalization_attempt_timestamp_ ||
        !lio_confirmation_healthy_.load()) return false;
    last_relocalization_attempt_timestamp_ = current_timestamp_;
    const auto attempt_health_generation = lio_health_generation_.load();
    if (remote_ready_) return RunIsolatedAttempt(input, attempt_health_generation);
    const auto attempt_begin = std::chrono::steady_clock::now();
    auto result = global_relocalizer_->AddFrame(input, current_lo_pose_, current_timestamp_);
    if (!result) return false;
    if (!result->attempted || !std::isfinite(result->timestamp) ||
        std::abs(result->timestamp - current_timestamp_) > 1e-6) {
        last_match_stats_.relocalization_reason = "fresh_retrieval_unavailable";
        return false;
    }

    // 阶段 2：检查检索结果并建立统计。
    if (!relocalization_event_active_) {
        relocalization_event_active_ = true;
        debug_event::Emit("开始全局重定位");
    }

    MatchStats summary;
    summary.relocalization_attempted = result->attempted;
    summary.relocalization_candidate_found = result->candidate_found;
    summary.relocalization_candidate_id = result->candidate_id;
    summary.relocalization_score = result->score;
    summary.relocalization_candidate_count = static_cast<int>(result->candidates.size());
    summary.relocalization_search_time_ms = result->search_time_ms;
    summary.relocalization_reason = result->reason;
    if (!result->accepted || result->candidates.empty()) {
        last_match_stats_ = summary;
        auto evidence = MakeFailureEvidence(input, summary,
            diagnostics::MatchFailureRecorder::Stage::kSearch, result->reason.c_str(), 1,
            options_.relocalization_min_overlap_ratio_);
        evidence.candidate_id = result->candidate_id;
        evidence.retrieval_score = result->score;
        evidence.query_points = result->point_count;
        evidence.query_descriptors = result->descriptor_count;
        evidence.search_ms = result->search_time_ms;
        evidence.refinement_backend = diagnostics::MatchFailureRecorder::Backend::kNone;
        // 检索到描述符 ID 不代表存在有效几何候选，不能把默认单位变换记为匹配位姿。
        RecordFailureEvidence(input,evidence);
        LOG(WARNING) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                     << "] event=LOC_RELOCALIZATION_REJECTED 全局重定位搜索被拒绝 reason=" << result->reason
                     << ", candidate=" << result->candidate_id << ", score=" << result->score
                     << ", points=" << result->point_count
                     << ", descriptors=" << result->descriptor_count
                     << ", search_ms=" << result->search_time_ms;
        std::ostringstream message;
        message << "全局重定位搜索失败: reason=" << result->reason
                << ", candidate=" << result->candidate_id
                << ", score=" << result->score
                << ", search_ms=" << result->search_time_ms;
        debug_event::Emit(message.str());
        relocalization_event_active_ = false;
        return false;
    }

    const std::size_t fresh_candidate_count = result->candidates.size();
    for (const auto& cached : relocalization_hypotheses_) {
        RelocalizationCandidate candidate;
        // 来源刻意不复用检索 ID 和得分；所有预检重新使用当前扫描计算。
        candidate.candidate_id = -1;
        candidate.T_world_imu = cached.T_map_odom * current_lo_pose_;
        result->candidates.push_back(candidate);
    }
    const auto same_cluster = [&](const SE3& a, const SE3& b) {
        const SE3 delta = a.inverse() * b;
        return delta.translation().norm() < options_.relocalization_candidate_separation_m_ &&
            delta.so3().log().norm() * 180.0 / M_PI < options_.relocalization_candidate_separation_deg_;
    };
    using EvidenceRecorder = diagnostics::MatchFailureRecorder;
    std::optional<EvidenceRecorder::Frame> best_failed_candidate;
    int best_failed_progress = -1;
    auto remember_failure = [&](EvidenceRecorder::Frame frame, int progress) {
        if (!best_failed_candidate || progress > best_failed_progress ||
            (progress == best_failed_progress &&
             ((frame.evaluated && (!best_failed_candidate->evaluated || frame.overlap > best_failed_candidate->overlap)) ||
              (!frame.evaluated && !best_failed_candidate->evaluated && frame.retrieval_score > best_failed_candidate->retrieval_score)))) {
            best_failed_candidate = frame;
            best_failed_progress = progress;
        }
    };
    auto candidate_evidence = [&](const RelocalizationCandidate& candidate, const MatchStats& stats,
                                  EvidenceRecorder::Stage stage, const char* detail,
                                  std::size_t maximum, double minimum) {
        auto frame = MakeFailureEvidence(input,stats,stage,detail,maximum,minimum);
        frame.candidate_available = true; frame.candidate_id = candidate.candidate_id;
        frame.retrieval_score = candidate.score;
        frame.query_points = result->point_count;
        frame.query_descriptors = result->descriptor_count;
        frame.search_ms = result->search_time_ms;
        frame.guess = EvidencePose(candidate.T_world_imu); frame.pose_available[0] = true;
        frame.refinement_backend = options_.relocalization_refinement_backend_ == "plane_icp" ?
            EvidenceRecorder::Backend::kPlaneIcp : EvidenceRecorder::Backend::kNdt;
        if (frame.refinement_backend != EvidenceRecorder::Backend::kNdt)
            frame.min_confidence = std::numeric_limits<double>::quiet_NaN();
        return frame;
    };

    // 阶段 3：预检地图并限制细化数量。
    std::vector<MapConsistencyResult> prechecks(result->candidates.size());
    if (!options_.enable_relocalization_map_consistency_) {
        for (auto& precheck : prechecks) precheck.passed = true;
    } else {
        const std::size_t worker_count = std::min(
            result->candidates.size(), relocalization_kdtrees_.size());
        std::vector<std::future<void>> workers;
        workers.reserve(worker_count);
        for (std::size_t worker = 0; worker < worker_count; ++worker) {
            workers.emplace_back(std::async(std::launch::async, [&, worker]() {
                for (std::size_t index = worker; index < result->candidates.size();
                     index += worker_count) {
                    prechecks[index] = EvaluateRelocalizationMapConsistency(
                        input, result->candidates[index].T_world_imu, worker,
                        options_.relocalization_precheck_min_overlap_ratio_,
                        static_cast<std::size_t>(
                            options_.relocalization_precheck_max_points_), diagnostics::OverlapGate::kEnforce,
                        evidence_ever_localized_ ? diagnostics::MatchPhase::kRelocalization : diagnostics::MatchPhase::kInitialization);
                }
            }));
        }
        for (auto& worker : workers) worker.get();
    }
    summary.relocalization_candidates_prechecked = static_cast<int>(prechecks.size());

    std::vector<std::size_t> refinement_indices;
    refinement_indices.reserve(result->candidates.size());
    for (std::size_t index = 0; index < result->candidates.size(); ++index) {
        const auto& candidate = result->candidates[index];
        if (!prechecks[index].passed) {
            MatchStats checked;
            checked.map_consistency_evaluated = prechecks[index].evaluated;
            checked.map_consistency_points = prechecks[index].points;
            checked.map_inside_xy_ratio = prechecks[index].inside_xy_ratio;
            checked.map_inside_xyz_ratio = prechecks[index].inside_xyz_ratio;
            checked.map_overlap_ratio = prechecks[index].overlap_ratio;
            checked.map_gravity_alignment_cos = prechecks[index].gravity_alignment_cos;
            checked.map_min_gravity_alignment_cos = prechecks[index].map_min_gravity_alignment_cos;
            auto evidence = candidate_evidence(candidate,checked,EvidenceRecorder::Stage::kMapPrecheck,
                "candidate_map_precheck_rejected",options_.relocalization_precheck_max_points_,
                options_.relocalization_precheck_min_overlap_ratio_);
            evidence.check = EvidencePose(candidate.T_world_imu);
            evidence.pose_available[2] = prechecks[index].evaluated;
            evidence.refinement_backend = EvidenceRecorder::Backend::kNone;
            evidence.min_confidence = std::numeric_limits<double>::quiet_NaN();
            remember_failure(evidence,1);
            LOG(WARNING) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                         << "] event=LOC_RELOCALIZATION_PRECHECK_REJECTED 候选未通过地图预检查 candidate="
                         << candidate.candidate_id << ", query_frames="
                         << candidate.query_submap_size << ", retrieval score=" << candidate.score
                         << ", pose=" << candidate.T_world_imu.translation().transpose()
                         << ", points=" << prechecks[index].points
                         << ", map_overlap_check_enabled=1"
                         << ", inside_xy=" << prechecks[index].inside_xy_ratio
                         << ", overlap=" << prechecks[index].overlap_ratio
                         << ", overlap_threshold="
                         << options_.relocalization_precheck_min_overlap_ratio_
                         << ", gravity_alignment_cos="
                         << prechecks[index].gravity_alignment_cos;
            continue;
        }
        refinement_indices.push_back(index);
    }

    const auto by_precheck = [&](std::size_t a, std::size_t b) {
        if (prechecks[a].overlap_ratio != prechecks[b].overlap_ratio)
            return prechecks[a].overlap_ratio > prechecks[b].overlap_ratio;
        return result->candidates[a].score > result->candidates[b].score;
    };
    // 粗配相近不能证明两个精配结果相同。新检索内部去重，历史解保留独立的复核机会。
    const bool compete = options_.relocalization_reject_ambiguous_;
    const auto limit = static_cast<std::size_t>(options_.relocalization_max_refinement_candidates_);
    const auto& candidates = result->candidates;
    std::stable_sort(refinement_indices.begin(), refinement_indices.end(), by_precheck);
    std::vector<std::size_t> fresh, history;
    for (const auto i : refinement_indices) {
        if (i >= fresh_candidate_count) {
            history.push_back(i);
        } else if (std::none_of(fresh.begin(), fresh.end(), [&](auto j) {
                       return same_cluster(candidates[i].T_world_imu, candidates[j].T_world_imu);
                   })) {
            fresh.push_back(i);
        }
    }
    std::vector<std::size_t> order;
    const auto enqueue = [&](std::size_t index) {
        if (std::find(order.begin(), order.end(), index) == order.end()) order.push_back(index);
    };
    const auto fresh_near = [&](const SE3& pose) {
        return std::find_if(fresh.begin(), fresh.end(), [&](auto i) {
            return same_cluster(candidates[i].T_world_imu, pose);
        });
    };
    if (pending_relocalization_.valid) {
        const auto it = fresh_near(pending_relocalization_.T_map_odom * current_lo_pose_);
        if (it != fresh.end()) enqueue(*it);
    }
    // 先验证上轮已成立的位置。优先尝试同簇新检索，若失败或精配到别处，再复核历史位置。
    // 一次只保留精配预算允许的历史解，不让新检索挤掉未核验的竞争位置。
    if (!compete && !fresh.empty()) enqueue(fresh.front());
    for (const auto i : history) {
        const auto it = fresh_near(candidates[i].T_world_imu);
        if (it != fresh.end()) enqueue(*it);
        if (compete || it == fresh.end()) enqueue(i);
    }
    for (auto i : fresh) enqueue(i);
    refinement_indices.clear();
    std::vector<std::size_t> truncated_indices;
    struct RefinedHypothesis {
        std::size_t index;
        SE3 pose;
        MatchStats stats;
        double refinement_score;
        bool fresh;
        RegionalGeometry::Summary geometry;
        bool motion_veto = false;
    };
    std::vector<RefinedHypothesis> refined_hypotheses;
    const auto refinement_begin = std::chrono::steady_clock::now();
    bool budget_deferred = false;

    // 阶段 4：逐个细化并验证地图。预算按实际精配次数计算，不能把未检查当成失败。
    std::vector<std::size_t> untested_history;
    bool target_missing = false;
    for (const std::size_t index : order) {
        const auto& candidate = candidates[index];
        const bool historical = index >= fresh_candidate_count;
        if (historical && std::any_of(refined_hypotheses.begin(), refined_hypotheses.end(),
                [&](const auto& h) { return same_cluster(h.pose, candidate.T_world_imu); })) continue;
        if (refinement_indices.size() >= limit) {
            truncated_indices.push_back(index);
            if (historical) untested_history.push_back(index);
            LOG(INFO) << "event=LOC_RELOCALIZATION_TRUNCATED 候选达到精配数量上限 candidate="
                      << candidate.candidate_id << " source=" << (historical ? "propagated" : "retrieved")
                      << " precheck_overlap=" << prechecks[index].overlap_ratio << " limit=" << limit;
            continue;
        }
        if (std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - refinement_begin).count() >=
            options_.relocalization_refinement_time_budget_ms_) {
            budget_deferred = true;
            if (historical) untested_history.push_back(index);
            continue;
        }
        refinement_indices.push_back(index);
        if (!PrepareRelocalizationTarget(candidate.T_world_imu)) {
            target_missing = true;
            if (historical) untested_history.push_back(index);
            remember_failure(candidate_evidence(candidate,MatchStats{},EvidenceRecorder::Stage::kRefinement,
                "refinement_target_unavailable",1,options_.relocalization_min_overlap_ratio_),2);
            LOG(WARNING) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                         << "] event=LOC_RELOCALIZATION_TARGET_UNAVAILABLE 候选精配准目标不可用 candidate="
                         << candidate.candidate_id << ", refinement_backend="
                         << options_.relocalization_refinement_backend_;
            continue;
        }
        SE3 refined_pose = candidate.T_world_imu;
        double refinement_score = 0.0;
        bool refinement_accepted = false;
        PointToPlaneRegistration::Result plane_result;
        if (options_.relocalization_refinement_backend_ == "ndt") {
            CloudPtr output(new PointCloudType);
            refinement_accepted = Localize(
                refined_pose, refinement_score, input, output);
        } else {
            std::shared_ptr<PointToPlaneRegistration> plane_registration;
            {
                UL lock(match_mutex_);
                plane_registration = relocalization_plane_registration_;
            }
            last_match_stats_ = MatchStats{};
            last_match_stats_.active_map_chunks =
                map_ ? map_->NumActiveChunks() : 0;
            if (plane_registration) {
                plane_result = plane_registration->Refine(input, refined_pose);
            }
            refinement_accepted = plane_result.success;
            refinement_score = std::isfinite(plane_result.rmse)
                                   ? 1.0 / (1.0 + plane_result.rmse)
                                   : 0.0;
            last_match_stats_.confidence = refinement_score;
            last_match_stats_.iterations = plane_result.iterations;
            last_match_stats_.success = refinement_accepted;
            LOG(INFO) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                      << "] event=LOC_RELOCALIZATION_PLANE_ICP 平面 ICP 精配准结果 candidate="
                      << candidate.candidate_id
                      << ", iterations=" << plane_result.iterations
                      << ", matches=" << plane_result.matches
                      << ", inlier_ratio=" << plane_result.inlier_ratio
                      << ", rmse=" << plane_result.rmse
                      << ", translation_correction="
                      << plane_result.translation_correction
                      << ", rotation_correction_deg="
                      << plane_result.rotation_correction_deg
                      << ", condition_number="
                      << plane_result.hessian_condition_number
                      << ", converged=" << plane_result.converged
                      << ", success=" << plane_result.success;
        }
        if (!refinement_accepted) {
            if (options_.relocalization_refinement_backend_ == "plane_icp" &&
                !options_.relocalization_debug_dir_.empty() &&
                plane_result.attempted_pose_valid) {
                const bool attempted_pose_map_passed =
                    ValidateRelocalizationMapConsistency(
                        input, plane_result.attempted_pose);
                LOG(INFO) << "GLOBAL_RELOCALIZATION["
                          << relocalization_backend_name_
                          << "] event=LOC_RELOCALIZATION_PLANE_ICP_REJECTED 平面 ICP 尝试位姿被拒绝 candidate="
                          << candidate.candidate_id << ", pose="
                          << plane_result.attempted_pose.translation().transpose()
                          << ", overlap="
                          << last_match_stats_.map_overlap_ratio
                          << ", map_consistency_passed="
                          << attempted_pose_map_passed;
            }
            auto evidence = candidate_evidence(candidate,last_match_stats_,EvidenceRecorder::Stage::kRefinement,
                options_.relocalization_refinement_backend_ == "plane_icp" ? "plane_icp_quality_rejected" :
                    last_match_stats_.registration_reason,
                options_.relocalization_map_consistency_max_points_,options_.relocalization_min_overlap_ratio_);
            // 精配质量失败时，即使诊断地图检查通过，也不将失败归因为地图或重力门控。
            evidence.reason = EvidenceRecorder::Reason::kRegistration;
            const bool attempted_pose_available = options_.relocalization_refinement_backend_ == "plane_icp" ?
                plane_result.attempted_pose_valid : last_match_stats_.registration_pose_available;
            if (attempted_pose_available) {
                const SE3& attempted = options_.relocalization_refinement_backend_ == "plane_icp" ? plane_result.attempted_pose : refined_pose;
                evidence.ndt = EvidencePose(attempted); evidence.pose_available[1] = true;
                if (evidence.evaluated) { evidence.check = EvidencePose(attempted); evidence.pose_available[2] = true; }
            }
            if (options_.relocalization_refinement_backend_ == "plane_icp") {
                evidence.plane_icp = {true,plane_result.converged,plane_result.matches,plane_result.inlier_ratio,
                    plane_result.rmse,plane_result.hessian_condition_number,
                    plane_result.translation_correction,plane_result.rotation_correction_deg};
            }
            remember_failure(evidence,2);
            LOG(WARNING) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                         << "] event=LOC_RELOCALIZATION_CANDIDATE_REJECTED 候选未通过精配准或地图验证 candidate="
                         << candidate.candidate_id << ", retrieval score=" << candidate.score
                         << ", refinement_backend="
                         << options_.relocalization_refinement_backend_
                         << ", refinement_score=" << refinement_score
                         << ", refined_pose=" << refined_pose.translation().transpose()
                         << ", overlap=" << last_match_stats_.map_overlap_ratio;
            continue;
        }
        RegionalGeometry regional(input->header.stamp);
        const bool collect_geometry = options_.regional_validation_ && compete &&
            options_.relocalization_refinement_backend_ == "plane_icp" && order.size() > 1;
        if (!ValidateRelocalizationMapConsistency(input, refined_pose, collect_geometry ? &regional : nullptr)) {
            auto evidence = candidate_evidence(candidate,last_match_stats_,EvidenceRecorder::Stage::kMapValidation,
                "refined_map_consistency_rejected",options_.relocalization_map_consistency_max_points_,
                options_.relocalization_min_overlap_ratio_);
            evidence.ndt = evidence.check = EvidencePose(refined_pose);
            evidence.pose_available = {{true,true,last_match_stats_.map_consistency_evaluated}};
            remember_failure(evidence,3);
            LOG(WARNING) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                         << "] event=LOC_RELOCALIZATION_CANDIDATE_REJECTED 候选未通过精配准或地图验证 candidate="
                         << candidate.candidate_id << ", retrieval score=" << candidate.score
                         << ", refinement_backend="
                         << options_.relocalization_refinement_backend_
                         << ", refinement_score=" << refinement_score
                         << ", refined_pose=" << refined_pose.translation().transpose()
                         << ", overlap=" << last_match_stats_.map_overlap_ratio;
            continue;
        }

        LOG(INFO) << "event=LOC_RELOCALIZATION_HYPOTHESIS 候选通过精配与地图检查 candidate="
                  << candidate.candidate_id << " source=" << (index < fresh_candidate_count ? "retrieved" : "propagated")
                  << " precheck_overlap=" << prechecks[index].overlap_ratio
                  << " overlap=" << last_match_stats_.map_overlap_ratio
                  << " refinement_score=" << refinement_score;
        const auto geometry = regional.Summarize();
        auto same = std::find_if(refined_hypotheses.begin(), refined_hypotheses.end(),
            [&](const auto& h) { return same_cluster(h.pose, refined_pose); });
        if (same == refined_hypotheses.end()) {
            refined_hypotheses.push_back({index, refined_pose, last_match_stats_, refinement_score, index < fresh_candidate_count, geometry});
        } else if (index < fresh_candidate_count && (!same->fresh || last_match_stats_.map_overlap_ratio > same->stats.map_overlap_ratio)) {
            // 同簇有真实新检索的精配解时，以该解作为确认依据。
            *same = {index, refined_pose, last_match_stats_, refinement_score, true, geometry};
        } else if (!same->fresh && last_match_stats_.map_overlap_ratio > same->stats.map_overlap_ratio) {
            *same = {index, refined_pose, last_match_stats_, refinement_score, false, geometry};
        }
    }

    if (options_.motion_validation_ && evidence_ever_localized_ && motion_evidence_.stamp == current_timestamp_) {
        const auto& lever = motion_evidence_.lidar_to_rear;
        for (auto& h : refined_hypotheses) {
            const Vec3d rear = h.pose * Vec3d(lever[0], lever[1], lever[2]);
            h.motion_veto = MotionReachability::Veto(motion_evidence_, current_timestamp_, rear.x(), rear.y());
        }
    }
    // 不对不同扫描的绝对分数排序。每个空间解都必须在同一批点上独立通过地图检查。
    auto winner = std::max_element(refined_hypotheses.begin(), refined_hypotheses.end(),
        [](const auto& a, const auto& b) { return a.stats.map_overlap_ratio < b.stats.map_overlap_ratio; });
    const bool has_match = winner != refined_hypotheses.end();
    bool ambiguous = compete && refined_hypotheses.size() > 1;
    const auto motion_rejected = std::count_if(refined_hypotheses.begin(), refined_hypotheses.end(),
        [](const auto& h) { return h.motion_veto; });
    const bool motion_conflict = has_match && winner->motion_veto;
    int regional_wins = 0;
    int checked_pairs = 0;
    if (ambiguous && !motion_conflict && !budget_deferred && !target_missing &&
        untested_history.empty() && truncated_indices.empty()) {
        for (const auto& rival : refined_hypotheses) {
            if (&rival == &*winner) continue;
            const auto cmp = CompareRegionalGeometry(winner->geometry, rival.geometry);
            const double gap = winner->stats.map_overlap_ratio - rival.stats.map_overlap_ratio;
            const bool distributed = cmp.winner == 1 && winner->stats.map_overlap_ratio >= .90 && gap >= .08;
            const bool surrounded = winner->stats.map_overlap_ratio >= .95 && gap >= .12 &&
                SurroundedAdvantage(cmp.a_support, cmp.a_lidars, cmp.a_wins, cmp.b_wins, cmp.sectors, cmp.margin);
            const bool supported = options_.regional_validation_ && (distributed || surrounded) &&
                winner->refinement_score >= rival.refinement_score;
            // 轮速只能否决不可达位置。若几何证据反向、地图近似平局或时间不连续，仍然等待。
            const bool impossible = rival.motion_veto && options_.regional_validation_ &&
                cmp.winner == 1 && winner->stats.map_overlap_ratio >= .90 && gap >= .02 &&
                winner->refinement_score >= rival.refinement_score;
            regional_wins += supported;
            checked_pairs += supported || impossible;
            LOG(INFO) << "event=LOC_RELOCALIZATION_COMPARISON 分区复核候选"
                      << " candidate=" << candidates[winner->index].candidate_id
                      << " rival=" << candidates[rival.index].candidate_id
                      << " support_mask=" << cmp.a_support << " win_mask=" << cmp.a_directions
                      << " lidar_mask=" << cmp.a_lidars
                      << " sectors=" << cmp.sectors << " region_wins=" << cmp.a_wins
                      << " region_losses=" << cmp.b_wins << " regional_margin=" << cmp.margin
                      << " overlap_gap=" << gap << " regional_excluded=" << supported
                      << " unreachable=" << impossible;
        }
        ambiguous = checked_pairs + 1 != static_cast<int>(refined_hypotheses.size());
    }

    LOG(INFO) << "event=LOC_RELOCALIZATION_COMPARISON 重定位候选比较完成 fresh_candidates=" << fresh_candidate_count
              << " region_exclusions=" << regional_wins
              << " lo_continuous=" << recovery_evidence_.valid
              << " motion_available=" << (motion_evidence_.stamp > 0 && motion_evidence_.stamp == current_timestamp_)
              << " motion_rejected=" << motion_rejected
              << " unresolved=" << ambiguous
              << " selected=" << refinement_indices.size() << " distinct_passed=" << refined_hypotheses.size()
              << " truncated=" << truncated_indices.size() << " budget_deferred=" << budget_deferred
              << " attempt_ms=" << std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - attempt_begin).count()
              << " refinement_ms=" << std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - refinement_begin).count();
    const auto defer = [&](const char* reason) {
        summary.relocalization_reason = reason;
        last_match_stats_ = summary;
        LOG(WARNING) << "event=LOC_RELOCALIZATION_DECISION_DEFERRED 重定位接受暂缓 reason=" << reason
                     << " distinct_passed=" << refined_hypotheses.size()
                     << " selected=" << refinement_indices.size() << " truncated=" << truncated_indices.size()
                     << " fresh_candidates=" << fresh_candidate_count
                     << " retained_hypotheses=" << relocalization_hypotheses_.size()
                     << " pending_confirmations=" << pending_relocalization_.confirmation_count
                     << " sensor_stamp=" << std::setprecision(17) << current_timestamp_;
        return false;
    };
    if (attempt_health_generation != lio_health_generation_.load() || !lio_confirmation_healthy_.load()) {
        pending_relocalization_ = PendingRelocalization{};
        relocalization_hypotheses_.clear();
        return defer("lio_health_changed");
    }
    // 同一路段的重复结构可能连续赢得几何投票。跨失锁比较独立的相对运动，
    // 仅否决明显冲突的第一名，不将第二名晋升为真值，也不把里程计计为一票。
    if (has_match) {
        const auto check = recovery_evidence_.Compare(current_timestamp_, attempt_health_generation, winner->pose);
        if (check.conflict()) {
            pending_relocalization_ = PendingRelocalization{};
            relocalization_hypotheses_.clear();
            LOG(WARNING) << "event=LOC_RELOCALIZATION_ODOMETRY_VETO 重定位与连续激光惯性里程计冲突"
                         << " candidate=" << candidates[winner->index].candidate_id
                         << " age_s=" << recovery_evidence_.age << " path_m=" << recovery_evidence_.path
                         << " xy_m=" << check.xy << " rotation_deg=" << check.degrees
                         << " max_xy_m=" << check.max_xy << " max_rotation_deg=" << check.max_degrees
                         << " sensor_stamp=" << std::setprecision(17) << current_timestamp_;
            return defer("lio_motion_conflict");
        }
    }
    // 竞争历史只提供反证，确认次数只认不同扫描上的唯一新检索。历史推进不续期。
    const bool truncated = (compete && !untested_history.empty()) ||
        std::any_of(truncated_indices.begin(), truncated_indices.end(), [&](auto i) {
            return i < fresh_candidate_count && (!has_match ||
                (prechecks[i].overlap_ratio >= prechecks[winner->index].overlap_ratio &&
                 !same_cluster(candidates[i].T_world_imu, winner->pose)));
        });
    if ((compete || motion_conflict) && pending_relocalization_.valid) {
        const SE3 predicted = pending_relocalization_.T_map_odom * current_lo_pose_;
        if (ambiguous || motion_conflict || (has_match && !same_cluster(predicted, winner->pose))) {
            // A → A+B → A 不得跨过歧义凑齐两票。预算用尽前已发现的异簇也能否决旧票。
            pending_relocalization_ = PendingRelocalization{};
        }
    }
    if (compete && (has_match || !untested_history.empty())) {
        std::vector<CachedRelocalizationHypothesis> next;
        next.reserve(limit);
        // 未能完成复核的旧解仍有否决权，先保留其原始时间，再加入本轮通过的空间解。
        for (const auto i : untested_history)
            next.push_back(relocalization_hypotheses_[i - fresh_candidate_count]);
        const SE3 odom_inverse = current_lo_pose_.inverse();
        for (const auto& h : refined_hypotheses) {
            if (next.size() >= limit) break;
            const double stamp = h.fresh ? current_timestamp_
                : relocalization_hypotheses_[h.index - fresh_candidate_count].timestamp;
            next.push_back({h.pose * odom_inverse, stamp, attempt_health_generation});
        }
        relocalization_hypotheses_.swap(next);
    }
    if (motion_conflict) return defer("motion_conflict");
    if (ambiguous) return defer("ambiguous");
    if (budget_deferred) return defer("budget_deferred");
    if (target_missing) return defer("refinement_target_unavailable");
    if (truncated) return defer("truncated_deferred");
    if (has_match) {
        const auto index = winner->index;
        const auto& candidate = candidates[index];
        const auto& refined_pose = winner->pose;
        const double refinement_score = winner->refinement_score;
        if (!winner->fresh) return defer("fresh_retrieval_support_missing");
        last_match_stats_ = winner->stats;
        // 阶段 5：完成所有选中候选的比较后，累计新检索的同簇确认。
        const MatchStats candidate_stats = last_match_stats_;
        summary.confidence = candidate_stats.confidence;
        summary.iterations = candidate_stats.iterations;
        summary.active_map_chunks = candidate_stats.active_map_chunks;
        summary.map_consistency_evaluated = candidate_stats.map_consistency_evaluated;
        summary.map_consistency_passed = candidate_stats.map_consistency_passed;
        summary.map_consistency_points = candidate_stats.map_consistency_points;
        summary.map_inside_xy_ratio = candidate_stats.map_inside_xy_ratio;
        summary.map_inside_xyz_ratio = candidate_stats.map_inside_xyz_ratio;
        summary.map_overlap_ratio = candidate_stats.map_overlap_ratio;
        summary.map_gravity_alignment_cos = candidate_stats.map_gravity_alignment_cos;
        summary.map_min_gravity_alignment_cos = candidate_stats.map_min_gravity_alignment_cos;
        summary.relocalization_candidate_found = true;
        summary.relocalization_candidate_id = candidate.candidate_id;
        summary.relocalization_score = candidate.score;
        summary.relocalization_query_submap_size = candidate.query_submap_size;

        // [loc-confirmation-consistency]
        // 比较 map→odom 关系，让车辆自身运动不被误判为候选跳变。
        const double confirmation_interval = pending_relocalization_.valid
                                                 ? current_timestamp_ - pending_relocalization_.timestamp
                                                 : 0.0;
        const bool confirmed = ConfirmRelocalization(refined_pose, winner->fresh);
        const int confirmation_count = pending_relocalization_.confirmation_count;
        // [loc-confirmation-consistency]
        pending_relocalization_.candidate_id = candidate.candidate_id;
        pending_relocalization_.query_submap_size = candidate.query_submap_size;
        pending_relocalization_.score = candidate.score;
        pending_relocalization_.ndt_confidence = refinement_score;
        summary.relocalization_confirmation_count = confirmation_count;
        if (!compete) {
            relocalization_hypotheses_.clear();
            for (const auto& h : refined_hypotheses)
                relocalization_hypotheses_.push_back({h.pose * current_lo_pose_.inverse(),
                    pending_relocalization_.created_timestamp, attempt_health_generation});
        }

        // [loc-confirmation-commit]
        if (!confirmed) {
            summary.relocalization_reason = "awaiting_consistent_window";
            last_match_stats_ = summary;
            auto evidence = candidate_evidence(candidate,candidate_stats,EvidenceRecorder::Stage::kConfirmation,
                "awaiting_consistent_window",options_.relocalization_map_consistency_max_points_,
                options_.relocalization_min_overlap_ratio_);
            evidence.reason = EvidenceRecorder::Reason::kConfirmation;
            evidence.ndt = evidence.check = EvidencePose(refined_pose);
            evidence.pose_available = {{true,true,candidate_stats.map_consistency_evaluated}};
            RecordFailureEvidence(input,evidence);
            LOG(INFO) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                      << "] event=LOC_RELOCALIZATION_CONFIRMING 等待重定位确认 candidate="
                      << candidate.candidate_id << ", count=" << confirmation_count
                      << "/" << options_.relocalization_confirmation_count_
                      << ", retrieval score=" << candidate.score
                      << ", search_ms=" << result->search_time_ms
                      << ", refinement_backend="
                      << options_.relocalization_refinement_backend_
                      << ", refinement_score=" << refinement_score
                      << ", overlap=" << summary.map_overlap_ratio
                      << ", confirmation_source=fresh_retrieval"
                      << ", confirmation_age_sec=" << current_timestamp_ - pending_relocalization_.created_timestamp
                      << ", interval=" << confirmation_interval
                      << ", pose=" << refined_pose.translation().transpose();
            return false;
        }

        // 精配最后一个候选可能加载了别处地图，提交前恢复胜出解的匹配目标。
        if (!PrepareRelocalizationTarget(refined_pose)) return defer("selected_target_unavailable");
        if (attempt_health_generation != lio_health_generation_.load() || !lio_confirmation_healthy_.load()) {
            pending_relocalization_ = PendingRelocalization{};
            relocalization_hypotheses_.clear();
            return defer("lio_health_changed");
        }
        if (worker_mode_) {
            // 子进程只能发回候选，提交、状态切换和 PGO 重置均由主进程负责。
            last_match_stats_ = summary;
            current_abs_pose_ = refined_pose;
            current_score_ = refinement_score;
            worker_interval_ = confirmation_interval;
            return true;
        }
        return CommitRelocalization(refined_pose, refinement_score, summary, confirmation_interval);
    }

    // 阶段 7：记录候选全部失败。
    summary.relocalization_reason = "all_candidates_rejected";
    last_match_stats_ = summary;
    if (best_failed_candidate) RecordFailureEvidence(input,*best_failed_candidate);
    pending_relocalization_ = PendingRelocalization{};
    relocalization_hypotheses_.clear();
    LOG(WARNING) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                 << "] event=LOC_RELOCALIZATION_ALL_REJECTED 所有 Top-K 候选均被拒绝 count="
                 << result->candidates.size() << ", search_ms=" << result->search_time_ms;
    std::ostringstream message;
    message << "全局重定位失败，所有候选均被拒绝: count="
            << result->candidates.size()
            << ", search_ms=" << result->search_time_ms;
    debug_event::Emit(message.str());
    relocalization_event_active_ = false;
    return false;
}

LidarLoc::MapConsistencyResult LidarLoc::EvaluateRelocalizationMapConsistency(
    const CloudPtr& input, const SE3& pose, std::size_t worker_index,
    double min_overlap_ratio, std::size_t maximum_points, diagnostics::OverlapGate overlap_gate,
    diagnostics::MatchPhase phase, RegionalGeometry* geometry) const {
    MapConsistencyResult result;
    result.map_min_gravity_alignment_cos = diagnostics::SelectMinGravityCos(
        phase, options_.relocalization_min_gravity_alignment_cos_, options_.tracking_map_min_gravity_alignment_cos_);
    result.evaluated = true;
    if (!input || input->empty()) { result.reason = "map_scan_unavailable"; return result; }
    if (!current_lo_pose_set_) { result.reason = "map_odometry_unavailable"; return result; }
    if (!relocalization_static_map_ || relocalization_static_map_->empty()) {
        result.reason = "map_target_unavailable"; return result;
    }
    if (worker_index >= relocalization_kdtrees_.size() || !relocalization_kdtrees_[worker_index]) {
        result.reason = "map_index_unavailable"; return result;
    }

    const std::size_t maximum = std::max<std::size_t>(1, maximum_points);
    const std::size_t stride = std::max<std::size_t>(
        1, (input->size() + maximum - 1) / maximum);
    std::size_t finite_index = 0;
    std::size_t evaluated_points = 0;
    std::size_t inside_xy = 0;
    std::size_t inside_xyz = 0;
    std::size_t overlap = 0;
    const double margin = options_.relocalization_bounds_margin_;
    const double maximum_distance_sq = options_.relocalization_nearest_neighbor_distance_ *
                                       options_.relocalization_nearest_neighbor_distance_;
    std::vector<int> nearest_index(1);
    std::vector<float> nearest_distance_sq(1);
    Eigen::Matrix3d lo_rotation;
    if (geometry) lo_rotation = current_lo_pose_.rotationMatrix();
    for (const auto& source : input->points) {
        if (!std::isfinite(source.x) || !std::isfinite(source.y) || !std::isfinite(source.z)) continue;
        if (finite_index++ % stride != 0) continue;

        const Vec3d position = pose * Vec3d(source.x, source.y, source.z);
        if (!position.allFinite()) continue;
        ++evaluated_points;
        PointType transformed = source;
        transformed.x = static_cast<float>(position.x());
        transformed.y = static_cast<float>(position.y());
        transformed.z = static_cast<float>(position.z());

        const bool xy_ok = position.x() >= relocalization_map_min_.x() - margin &&
                           position.x() <= relocalization_map_max_.x() + margin &&
                           position.y() >= relocalization_map_min_.y() - margin &&
                           position.y() <= relocalization_map_max_.y() + margin;
        const bool xyz_ok = xy_ok &&
                            position.z() >= relocalization_map_min_.z() - margin &&
                            position.z() <= relocalization_map_max_.z() + margin;
        if (xy_ok) ++inside_xy;
        if (xyz_ok) ++inside_xyz;
        // 超出按近邻距离扩展的地图包围盒的点不可能重合，无需查询近邻。
        const double search_margin =
            options_.relocalization_nearest_neighbor_distance_;
        const bool can_have_neighbor =
            position.x() >= relocalization_map_min_.x() - search_margin &&
            position.x() <= relocalization_map_max_.x() + search_margin &&
            position.y() >= relocalization_map_min_.y() - search_margin &&
            position.y() <= relocalization_map_max_.y() + search_margin &&
            position.z() >= relocalization_map_min_.z() - search_margin &&
            position.z() <= relocalization_map_max_.z() + search_margin;
        const bool found = can_have_neighbor &&
            relocalization_kdtrees_[worker_index]->nearestKSearch(
                transformed, 1, nearest_index, nearest_distance_sq) > 0;
        if (found && nearest_distance_sq[0] <= maximum_distance_sq) ++overlap;
        if (geometry) {
            const Vec3d local = lo_rotation * Vec3d(source.x, source.y, source.z);
            geometry->Observe(local.x(), local.y(), local.z(), source.lidar_id,
                              found ? nearest_distance_sq[0] : std::numeric_limits<double>::infinity(),
                              maximum_distance_sq);
        }
    }

    result.points = evaluated_points;
    if (evaluated_points == 0) { result.reason = "map_no_valid_points"; return result; }
    const double denominator = static_cast<double>(evaluated_points);
    result.inside_xy_ratio = static_cast<double>(inside_xy) / denominator;
    result.inside_xyz_ratio = static_cast<double>(inside_xyz) / denominator;
    result.overlap_ratio = static_cast<double>(overlap) / denominator;
    const SE3 T_map_odom = pose * current_lo_pose_.inverse();
    result.gravity_alignment_cos = T_map_odom.rotationMatrix()(2, 2);
    result.passed =
        result.inside_xy_ratio >= options_.relocalization_min_inside_xy_ratio_ &&
        diagnostics::PassOverlapGate(result.overlap_ratio, min_overlap_ratio, overlap_gate) &&
        diagnostics::PassesMinGravityCos(result.gravity_alignment_cos, result.map_min_gravity_alignment_cos);
    result.reason = result.passed ? "accepted" :
        result.inside_xy_ratio < options_.relocalization_min_inside_xy_ratio_ ? "map_bounds" :
        !diagnostics::ValidOverlap(result.overlap_ratio, min_overlap_ratio) ? "map_overlap_invalid" :
        diagnostics::OverlapGateEnabled(overlap_gate) && result.overlap_ratio < min_overlap_ratio ? "map_overlap" : "map_gravity";
    return result;
}

void LidarLoc::ApplyMapConsistencyResult(const MapConsistencyResult& result) {
    last_match_stats_.map_consistency_evaluated = result.evaluated;
    last_match_stats_.map_consistency_passed = result.passed;
    last_match_stats_.map_rejection_reason = result.reason;
    last_match_stats_.map_consistency_points = result.points;
    last_match_stats_.map_inside_xy_ratio = result.inside_xy_ratio;
    last_match_stats_.map_inside_xyz_ratio = result.inside_xyz_ratio;
    last_match_stats_.map_overlap_ratio = result.overlap_ratio;
    last_match_stats_.map_gravity_alignment_cos = result.gravity_alignment_cos;
    last_match_stats_.map_min_gravity_alignment_cos = result.map_min_gravity_alignment_cos;
}

bool LidarLoc::ValidateRelocalizationMapConsistency(const CloudPtr& input, const SE3& pose, RegionalGeometry* geometry) {
    if (!options_.enable_relocalization_map_consistency_) return true;
    const MapConsistencyResult result =
        EvaluateRelocalizationMapConsistency(
            input, pose, 0, options_.relocalization_min_overlap_ratio_,
            static_cast<std::size_t>(
                options_.relocalization_map_consistency_max_points_), diagnostics::OverlapGate::kEnforce,
            evidence_ever_localized_ ? diagnostics::MatchPhase::kRelocalization : diagnostics::MatchPhase::kInitialization, geometry);
    ApplyMapConsistencyResult(result);

    if (!options_.relocalization_debug_dir_.empty() && input && !input->empty()) {
        CloudPtr scan_world(new PointCloudType);
        const std::size_t maximum =
            static_cast<std::size_t>(options_.relocalization_map_consistency_max_points_);
        const std::size_t stride =
            std::max<std::size_t>(1, (input->size() + maximum - 1) / maximum);
        std::size_t finite_index = 0;
        scan_world->reserve(std::min(input->size(), maximum));
        for (const auto& source : input->points) {
            if (!std::isfinite(source.x) || !std::isfinite(source.y) ||
                !std::isfinite(source.z)) {
                continue;
            }
            if (finite_index++ % stride != 0) continue;
            const Vec3d position = pose * Vec3d(source.x, source.y, source.z);
            if (!position.allFinite()) continue;
            PointType transformed = source;
            transformed.x = static_cast<float>(position.x());
            transformed.y = static_cast<float>(position.y());
            transformed.z = static_cast<float>(position.z());
            scan_world->push_back(transformed);
        }
        SaveRelocalizationBirdseye(
            relocalization_static_map_, scan_world,
            relocalization_map_min_, relocalization_map_max_, last_match_stats_);
    }

    LOG(INFO) << "MAP_CONSISTENCY points=" << result.points
              << ", global_map_points="
              << (relocalization_static_map_ ? relocalization_static_map_->size() : 0)
              << ", inside_xy=" << result.inside_xy_ratio
              << ", inside_xyz=" << result.inside_xyz_ratio
              << ", overlap=" << result.overlap_ratio
              << ", map_overlap_check_enabled=1"
              << std::setprecision(17)
              << ", gravity_alignment_cos=" << result.gravity_alignment_cos
              << ", map_min_gravity_cos=" << result.map_min_gravity_alignment_cos
              << ", map_z=[" << relocalization_map_min_.z() << ", "
              << relocalization_map_max_.z() << "]"
              << ", passed=" << result.passed;
    return result.passed;
}

void LidarLoc::SaveRelocalizationBirdseye(const CloudPtr& static_map, const CloudPtr& scan_world,
                                          const Vec3d& map_min, const Vec3d& map_max,
                                          const MatchStats& stats) {
    if (options_.relocalization_debug_dir_.empty() || !static_map || !scan_world) return;

    try {
        const std::filesystem::path directory(options_.relocalization_debug_dir_);
        std::filesystem::create_directories(directory);
        const int index = ++relocalization_debug_index_;
        std::ostringstream stem;
        stem << "map_consistency_" << std::setw(4) << std::setfill('0') << index;
        pcd_io::SaveWorldCloudBinaryCompressed(
            (directory / (stem.str() + "_scan_world.pcd")).string(), *scan_world);

        Vec3d view_min = map_min;
        Vec3d view_max = map_max;
        for (const auto& point : scan_world->points) {
            if (!std::isfinite(point.x) || !std::isfinite(point.y)) continue;
            view_min.x() = std::min(view_min.x(), static_cast<double>(point.x));
            view_min.y() = std::min(view_min.y(), static_cast<double>(point.y));
            view_max.x() = std::max(view_max.x(), static_cast<double>(point.x));
            view_max.y() = std::max(view_max.y(), static_cast<double>(point.y));
        }
        view_min.x() -= 2.0;
        view_min.y() -= 2.0;
        view_max.x() += 2.0;
        view_max.y() += 2.0;
        constexpr int image_size = 1600;
        constexpr int padding = 40;
        cv::Mat image(image_size, image_size, CV_8UC3, cv::Scalar(20, 20, 20));
        const double range_x = std::max(1e-6, view_max.x() - view_min.x());
        const double range_y = std::max(1e-6, view_max.y() - view_min.y());
        const double scale = std::min((image_size - 2.0 * padding) / range_x,
                                      (image_size - 2.0 * padding) / range_y);
        auto pixel = [&](double x, double y) {
            return cv::Point(static_cast<int>(padding + (x - view_min.x()) * scale),
                             static_cast<int>(image_size - padding - (y - view_min.y()) * scale));
        };

        for (const auto& point : static_map->points) {
            if (!std::isfinite(point.x) || !std::isfinite(point.y)) continue;
            const cv::Point p = pixel(point.x, point.y);
            if (p.x >= 0 && p.x < image.cols && p.y >= 0 && p.y < image.rows) {
                image.at<cv::Vec3b>(p) = cv::Vec3b(95, 95, 95);
            }
        }
        cv::rectangle(image, pixel(map_min.x(), map_max.y()), pixel(map_max.x(), map_min.y()),
                      cv::Scalar(0, 210, 255), 2);
        const std::array<cv::Scalar, 4> lidar_colors = {
            cv::Scalar(255, 120, 40), cv::Scalar(80, 220, 80),
            cv::Scalar(40, 200, 255), cv::Scalar(220, 80, 220)};
        const double margin = options_.relocalization_bounds_margin_;
        for (const auto& point : scan_world->points) {
            if (!std::isfinite(point.x) || !std::isfinite(point.y)) continue;
            const bool inside = point.x >= map_min.x() - margin && point.x <= map_max.x() + margin &&
                                point.y >= map_min.y() - margin && point.y <= map_max.y() + margin;
            const cv::Scalar color = inside ? lidar_colors[static_cast<std::size_t>(point.lidar_id) % 4]
                                            : cv::Scalar(30, 30, 255);
            cv::circle(image, pixel(point.x, point.y), 1, color, -1, cv::LINE_AA);
        }
        std::ostringstream label;
        label << std::fixed << std::setprecision(3)
              << "inside_xy=" << stats.map_inside_xy_ratio
              << " inside_xyz=" << stats.map_inside_xyz_ratio
              << " overlap=" << stats.map_overlap_ratio
              << " overlap_check_enabled=1"
              << " gravity=" << stats.map_gravity_alignment_cos
              << " pass=" << (stats.map_consistency_passed ? "yes" : "no");
        cv::putText(image, label.str(), cv::Point(45, 32), cv::FONT_HERSHEY_SIMPLEX, 0.75,
                    stats.map_consistency_passed ? cv::Scalar(80, 230, 80) : cv::Scalar(50, 80, 255), 2,
                    cv::LINE_AA);
        cv::imwrite((directory / (stem.str() + "_birdseye.png")).string(), image);
    } catch (const std::exception& error) {
        LOG(WARNING) << "event=LOC_BIRDSEYE_SAVE_FAILED 重定位俯视调试图保存失败 detail=" << error.what();
    }
}

void LidarLoc::ResetLastPose(const SE3& last_pose) {
    last_abs_pose_ = last_pose;

    // 此操作不清空动态图层。

    return;
}

bool LidarLoc::TryOtherSolution(CloudPtr input, SE3& pose) {
    double fitness_score;
    SE3 pose_esti = pose;
    CloudPtr output_cloud(new PointCloudType);

    bool loc_success = Localize(pose_esti, fitness_score, input, output_cloud);

    if (loc_success) {
        // 激光重置逻辑
        float score_th = std::min(1.5 * current_score_, current_score_ + 0.3);
        if (fitness_score > score_th && fitness_score > 1.0) {
            // 显著好于现在的估计
            LOG(WARNING) << "event=LOC_RTK_ACCEPTED RTK 解明显更优 score=" << fitness_score << " " << current_score_;
            pose = pose_esti;
            localization_result_.lidar_loc_smooth_flag_ = false;
            return true;
        } else {
            LOG(INFO) << "event=LOC_RTK_REJECTED 未采用 RTK 解 score=" << fitness_score << " " << current_score_;
            return false;
        }
    }
    return false;
}

bool LidarLoc::PrepareRelocalizationTarget(const SE3& pose) {
    // 独立平面精配进程没有地图线程或动态写入，只在 LoadOnPose 确认同格时复用。
    // 跨网格即重建，即使两次加载的块数或静态更新标志相同也不复用。
    const bool reuse = worker_mode_ && options_.relocalization_refinement_backend_ == "plane_icp" &&
        map_->HasSameLoadGrid(pose) && relocalization_plane_registration_ &&
        relocalization_plane_registration_->HasTarget();
    map_->LoadOnPose(pose);
    return reuse || UpdateGlobalMap();
}

bool LidarLoc::UpdateGlobalMap() {
    const bool profiling_enabled = profiling::ComputeProfilingEnabled();
    profiling::Stopwatch outer_profile_timer(profiling_enabled);
    std::shared_ptr<PointToPlaneRegistration> plane_registration;
    bool plane_target_ready = true;
    if (options_.relocalization_refinement_backend_ == "plane_icp") {
        plane_registration = std::make_shared<PointToPlaneRegistration>(
            options_.relocalization_plane_icp_options_);
        plane_target_ready = plane_registration->SetTarget(map_->GetAllMap());
        if (!plane_target_ready) {
            LOG(ERROR) << "event=LOC_PLANE_ICP_TARGET_FAILED 无法从已加载的局部地图构建平面 ICP 目标";
        }
        // 独立进程只做平面精配，主进程在提交前仍完整重建并检查跟踪目标。
        if (worker_mode_) {
            UL lock(match_mutex_);
            relocalization_plane_registration_ = plane_target_ready ? std::move(plane_registration) : nullptr;
            return plane_target_ready;
        }
    }

    NDTType::Ptr ndt(new NDTType());
    ndt->setResolution(1.0);
    ndt->setNeighborhoodSearchMethod(pclomp::DIRECT7);
    ndt->setOulierRatio(0.45);
    ndt->setStepSize(0.1);
    // 刷新地图时保留启动时的跟踪匹配参数。
    ndt->setTransformationEpsilon(0.01);
    ndt->setMaximumIterations(20);
    ndt->setNumThreads(compute_budget_.ndt_threads);

    map_->SetNewTargetForNDT(ndt);
    ndt->initCompute();

    UL lock(match_mutex_);
    pcl_ndt_ = ndt;
    if (options_.relocalization_refinement_backend_ == "plane_icp") {
        relocalization_plane_registration_ =
            plane_target_ready ? std::move(plane_registration) : nullptr;
    }

    if (!loc_inited_) {
        NDTType::Ptr ndt_rough(new NDTType());
        ndt_rough->setResolution(5.0);
        ndt_rough->setNeighborhoodSearchMethod(pclomp::DIRECT7);
        ndt_rough->setStepSize(0.1);
        ndt_rough->setMaximumIterations(4);
        ndt_rough->setNumThreads(compute_budget_.ndt_threads);

        map_->SetNewTargetForNDT(ndt_rough);
        // ndt_rough->initCompute();

        pcl_ndt_rough_ = ndt_rough;
    }

    if (options_.enable_icp_adjust_) {
        ICPType::Ptr icp(new ICPType());
        CloudPtr map_cloud(new PointCloudType);
        pcl::VoxelGrid<PointType> voxel;
        auto sz = 0.5;
        voxel.setLeafSize(sz, sz, sz);
        voxel.setInputCloud(map_->GetAllMap());
        voxel.filter(*map_cloud);
        icp->setInputTarget(map_cloud);
        icp->setMaximumIterations(4);
        icp->setTransformationEpsilon(0.01);
        pcl_icp_ = icp;
    }

    if (profiling_enabled) {
        const profiling::TimingSample outer_timing = outer_profile_timer.Stop();
        LOG(INFO) << "COMPUTE_BENCH_EVENT module=lidar_loc_map_update"
                  << " active_map_chunks=" << (map_ ? map_->NumActiveChunks() : 0)
                  << ' ' << profiling::FormatTimingSample("outer", outer_timing);
    }

    return plane_target_ready;
}

void LidarLoc::UpdateMapThread() {
    LOG(INFO) << "event=LOC_MAP_THREAD_STARTED 地图更新线程已启动";
    while (!update_map_quit_) {
        if (map_->MapUpdated() || map_->DynamicMapUpdated()) {
            UpdateGlobalMap();

            if (ui_) {
                ui_->UpdatePointCloudGlobal(map_->GetStaticCloud());
                ui_->UpdatePointCloudDynamic(map_->GetDynamicCloud());
            }

            map_->CleanMapUpdate();
        }
        usleep(10000);
    }
}

void LidarLoc::SetInitialPose(SE3 init_pose) {
    UL lock(initial_pose_mutex_);
    relocalization_channel_.reset();
    overlap_reset_requested_.store(true);
    confirmation_reset_requested_.store(true);
    motion_history_.Reset();
    loc_inited_ = false;
    if (match_failure_recorder_) match_failure_recorder_->ObserveTracking(false);
    // map_->ClearMap();

    initial_pose_set_ = true;
    initial_pose_ = init_pose;
    LOG(INFO) << "event=LOC_INITIAL_POSE 已设置初始位姿 pose=" << initial_pose_.translation().transpose();
}

void LidarLoc::RequestGlobalRelocalization() {
    UL lock(initial_pose_mutex_);
    relocalization_channel_.reset();
    overlap_reset_requested_.store(true);
    loc_inited_ = false;
    if (match_failure_recorder_) match_failure_recorder_->ObserveTracking(false);
    initial_pose_set_ = false;
    match_fail_count_ = 0;
    last_match_stats_ = MatchStats{};
    pending_relocalization_ = PendingRelocalization{};
    relocalization_hypotheses_.clear();
    last_relocalization_attempt_timestamp_ = -std::numeric_limits<double>::infinity();
    relocalization_event_active_ = true;
    if (global_relocalizer_) global_relocalizer_->ResetQuery();
    LOG(WARNING) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                 << "] event=LOC_RELOCALIZATION_REQUESTED 已请求全局重定位";
    debug_event::Emit("开始全局重定位");
}

bool LidarLoc::ConsumeIntegrationReset(const ImplementEchoFrame& frame) {
    if (frame.integration_reset_generation <= seen_integration_reset_) return false;
    seen_integration_reset_ = frame.integration_reset_generation;
    raw_motion_guard_.Reset();
    recovery_odometry_.Reset();
    return options_.reacquire_after_lio_reset_ && loc_inited_ && RelocalizationReady();
}

void LidarLoc::Align(const CloudPtr& input, const ImplementEchoFrame& echo_frame,
                     std::size_t degraded_ndt_limit) {
    // 前端在断流时保留旧位姿并重接 IMU 积分。跨该边界的相对运动不再可用。
    // 同一代只触发一次，通过原有全局检索、地图校验和多次确认后才能恢复跟踪。
    if (ConsumeIntegrationReset(echo_frame)) {
        LOG(WARNING) << "event=LOC_LIO_INTEGRATION_RESET 里程计积分已中断，重新确认地图位姿 generation="
                     << seen_integration_reset_;
        RequestGlobalRelocalization();
    }
    if (overlap_reset_requested_.exchange(false)) {
        recovery_odometry_.Reset();
        raw_motion_guard_.Reset();
        overlap_observer_.ResetContinuity();
        implement_filter_.Reset();
    }
    // 阶段 1：对齐帧时间与里程计。
    // 输入必须非空
    assert(input != nullptr);

    // 点云去畸变定到了结束时间，所以该点云的定位也是到结束时间的
    const double interval = echo_frame.scan_interval > 0 ? echo_frame.scan_interval : lo::lidar_time_interval;
    double current_time = math::ToSec(input->header.stamp) + interval;
    current_timestamp_ = current_time;
    // Match-thread-only local snapshot. The pose is map_from_lidar, wheel speed is at the rear axle.
    const Vec3d motion_lever = -(echo_frame.body_rotation.cast<double>().transpose() * motion_body_);
    const bool motion_ready = options_.motion_validation_ && motion_body_valid_ && motion_lever.allFinite() &&
        echo_frame.healthy && echo_frame.health_generation == lio_health_generation_.load() &&
        std::abs(echo_frame.stamp - current_time) < .005 &&
        std::abs(echo_frame.body_rotation.determinant() - 1.f) < .001f;
    motion_evidence_ = {};
    if (!loc_inited_ && evidence_ever_localized_ && motion_ready) {
        motion_evidence_ = motion_history_.Snapshot(current_time, true);
        motion_evidence_.lidar_to_rear = {motion_lever.x(), motion_lever.y(), motion_lever.z()};
    }

    if (!profiling::ReduceNonessentialOverhead()) {
        LOG(INFO) << "event=LOC_TIMESTAMP 当前定位时间 timestamp=" << std::fixed << std::setprecision(12)
                  << current_timestamp_;
    }

    // 设置当前帧对应的rel_pose
    profiling::Stopwatch assign_pose_profile_timer(profiling::ComputeProfilingEnabled());
    const bool lo_pose_assigned = AssignLOPose(current_time);
    if (!lo_pose_assigned) {
        LOG(WARNING) << "event=LOC_LO_POSE_UNAVAILABLE 无法获取激光里程计位姿";
    }
    debug_event::ReportState("lidar_loc_lo_pose_assignment", !lo_pose_assigned,
                             "激光定位未能获取 LO 位姿",
                             "激光定位获取 LO 位姿已恢复",
                             std::chrono::milliseconds(500));

    const bool dr_pose_assigned = AssignDRPose(current_time);
    if (!dr_pose_assigned) {
        LOG(WARNING) << "event=LOC_DR_POSE_UNAVAILABLE 无法获取航位推算位姿";
    }
    debug_event::ReportState("lidar_loc_dr_pose_assignment", !dr_pose_assigned,
                             "激光定位未能获取 DR 位姿",
                             "激光定位获取 DR 位姿已恢复",
                             std::chrono::milliseconds(500));
    frame_profiling_.assign_pose = assign_pose_profile_timer.Stop();

    // 普通地图失锁不打断激光惯性轨迹。显式重置、断帧或 LIO 健康代次改变则清除历史。
    recovery_evidence_ = recovery_odometry_.Observe(
        current_time, current_lo_pose_, lio_health_generation_.load(),
        lo_pose_assigned && current_lo_pose_set_ && lio_confirmation_healthy_.load() && echo_frame.healthy,
        echo_frame.recovery);
    raw_motion_guard_.BeginFrame(current_time);
    if (!loc_inited_ || parking_ || !lo_pose_assigned) {
        implement_filter_.Reset();
        raw_motion_guard_.Reset();
    }
    // 阶段 2：处理静止保持。
    if (parking_ && loc_inited_) {
        if (match_failure_recorder_) match_failure_recorder_->ObserveTracking(false);
        if (!profiling::ReduceNonessentialOverhead()) {
            LOG(INFO) << "车辆静止，不做匹配";
        }

        profiling::Stopwatch state_update_profile_timer(
            profiling::ComputeProfilingEnabled());
        UpdateState(input);
        frame_profiling_.state_update = state_update_profile_timer.Stop();
        current_abs_pose_ = last_abs_pose_;
        lidar_loc_pose_queue_.emplace_back(current_time, current_abs_pose_);

        UL lock(result_mutex_);
        localization_result_.timestamp_ = current_time;
        localization_result_.pose_ = current_abs_pose_;

        if (options_.enable_parking_static_) {
            localization_result_.is_parking_ = true;
            localization_result_.valid_ = true;
        }
        return;
    }

    // 阶段 3：执行首次定位或重定位。
    if (!loc_inited_) {
        UL lock_init(initial_pose_mutex_);
        if (!profiling::ReduceNonessentialOverhead()) LOG(INFO) << "event=LOC_INITIALIZING 正在初始化激光定位";
        SetInitRltState();
        last_match_stats_ = MatchStats{};

        // 队列里旧代次的扫描不能为新一轮重定位提供支持。
        if (echo_frame.stamp > 0 && (!echo_frame.healthy ||
            echo_frame.health_generation != lio_health_generation_.load() ||
            std::abs(echo_frame.stamp - current_time) >= .005)) {
            last_match_stats_.relocalization_reason = "stale_lio_frame";
            return;
        }

        if (initial_pose_set_) {
            // 尝试在给定点初始化
            if (InitWithFP(input, initial_pose_)) {
                LOG(INFO) << "event=LOC_EXTERNAL_INITIAL_POSE 使用外部位姿初始化 pose=" << initial_pose_.translation().transpose();
                initial_pose_set_ = false;
                return;
            }
        }

        if (options_.init_with_fp_) {
            // 从功能点初始化
            // 如果之前尝试过，那么需要间隔一段时间再进行搜索
            if (!fp_init_fail_pose_vec_.empty() && current_dr_pose_set_) {
                SE3 last_tried_pose = fp_init_fail_pose_vec_.back();
                bool should_try =
                    (current_time - fp_last_tried_time_) > 2.0 ||
                    (current_dr_pose_.translation() - last_tried_pose.translation()).norm() > 0.3 ||
                    (current_dr_pose_.so3().inverse() * last_tried_pose.so3()).log().norm() > 10 * M_PI / 180.0;
                if (!should_try) {
                    if (!profiling::ReduceNonessentialOverhead()) {
                        LOG(INFO) << "event=LOC_INIT_RETRY_SKIPPED 跳过当前初始化尝试，请移至其他位置";
                    }
                    return;
                }
            } else {
                if (!profiling::ReduceNonessentialOverhead()) {
                    LOG(INFO) << "event=LOC_FP_ATTEMPTS 固定点初始化尝试次数 count=" << fp_init_fail_pose_vec_.size()
                              << ", dr pose set: " << current_dr_pose_set_;
                }
            }

            auto all_fps = map_->GetAllFP();
            bool fp_init_success = false;
            for (const auto& fp : all_fps) {
                profiling::Stopwatch fp_map_load_profile_timer(
                    profiling::ComputeProfilingEnabled());
                map_->LoadOnPose(fp.pose_);
                AccumulateTiming(frame_profiling_.map_load,
                                 fp_map_load_profile_timer.Stop());
                if (InitWithFP(input, fp.pose_)) {
                    LOG(INFO) << "event=LOC_FP_INITIALIZING 使用固定点初始化 name=" << fp.name_;
                    fp_init_success = true;
                    break;
                }
            }

            if (!fp_init_success) {
                if (!profiling::ReduceNonessentialOverhead()) {
                    LOG(INFO) << "event=LOC_FP_INIT_FAILED 固定点初始化失败";
                }
                if (current_dr_pose_set_) {
                    if (!profiling::ReduceNonessentialOverhead()) {
                        LOG(INFO) << "event=LOC_FP_FAILURE_RECORDED 已记录固定点初始化失败 timestamp=" << std::setprecision(12)
                                  << current_time << ", pose: "
                                  << current_dr_pose_.translation().transpose();
                    }
                    fp_last_tried_time_ = current_time;
                    fp_init_fail_pose_vec_.emplace_back(current_dr_pose_);
                }
            } else {
                fp_last_tried_time_ = 0;
                fp_init_fail_pose_vec_.clear();
            }
        }

        profiling::Stopwatch relocalization_profile_timer(
            profiling::ComputeProfilingEnabled());
        if (remote_ready_ && loc_inited_) return;  // 功能点已成功，无需启动全局检索。
        const bool relocalization_complete = TryGlobalRelocalization(input);
        frame_profiling_.relocalization_poll = relocalization_profile_timer.Stop();
        if (relocalization_complete) return;

        // 初始化未成功时，不往下走流程
        return;
    }

    // 阶段 4：构造跟踪初值。
    // LO 预测与自身外推不同，后者容易受噪声影响。

    // [loc-lo-prior]
    SE3 guess_from_lo = last_abs_pose_;
    if (last_lo_pose_set_ && current_lo_pose_set_) {
        // 如果有里程计，则用两个时刻的相对定位来递推，估计一个当前pose的初值
        const SE3 delta = last_lo_pose_.inverse() * current_lo_pose_;
        guess_from_lo = last_abs_pose_ * delta;

        if (!profiling::ReduceNonessentialOverhead()) {
            LOG(INFO) << "event=LOC_LO_POSE 当前激光里程计位姿 pose=" << current_lo_pose_.translation().transpose();
            LOG(INFO) << "event=LOC_LAST_LO_POSE 上次激光里程计位姿 pose=" << last_lo_pose_.translation().transpose();
            LOG(INFO) << "event=LOC_LO_MOTION 激光里程计相对运动 delta=" << delta.translation().transpose();
            LOG(INFO) << "event=LOC_LAST_ABS_POSE 上次绝对定位位姿 pose=" << last_abs_pose_.translation().transpose();
            // guess_from_lo.translation()[2] = 0;
            LOG(INFO) << "event=LOC_LO_GUESS 使用激光里程计预测匹配初值 pose=" << guess_from_lo.translation().transpose();
        }
    }
    // [loc-lo-prior]

    SE3 guess_from_self = guess_from_lo;
    if (lidar_loc_pose_queue_.size() >= 2) {
        SE3 pred;
        TimedPose match;
        if (math::PoseInterp<TimedPose>(
                current_time, lidar_loc_pose_queue_, [](const TimedPose& p) { return p.timestamp_; },
                [](const TimedPose& p) { return p.pose_; }, pred, match, 2.0)) {
            guess_from_self = pred;
        }
    }

    // SE3 guess_from_dr = guess_from_lo;
    // if (last_dr_pose_set_ && current_dr_pose_set_) {
    //     const SE3 delta = last_dr_pose_.inverse() * current_dr_pose_;
    //     guess_from_dr = last_abs_pose_ * delta;
    //     // guess_from_dr.translation()[2] = 0;
    // }

    // bool try_dr = false;
    // if (((guess_from_dr.translation() - guess_from_lo.translation()).norm() >= try_other_guess_trans_th_ ||
    //      (guess_from_dr.so3().inverse() * guess_from_lo.so3()).log().norm() >= try_other_guess_rot_th_)) {
    //     LOG(INFO) << "trying dr pose: " << guess_from_dr.translation().transpose() << ", "
    //               << (guess_from_dr.so3().inverse() * guess_from_lo.so3()).log().norm()
    //               << ", vel_norm: " << current_vel_b_.norm();
    //     try_dr = true;
    // }

    bool try_self = false;
    // if (options_.try_self_extrap_) {
    //     if (((guess_from_self.translation() - guess_from_lo.translation()).norm() >= try_other_guess_trans_th_ ||
    //          (guess_from_self.so3().inverse() * guess_from_lo.so3()).log().norm() >= try_other_guess_rot_th_) &&
    //         ((guess_from_dr.translation() - guess_from_self.translation()).norm() >= try_other_guess_trans_th_ ||
    //          (guess_from_dr.so3().inverse() * guess_from_self.so3()).log().norm() >= try_other_guess_rot_th_)) {
    //         LOG(INFO) << "trying self extrap pose: " << guess_from_self.translation().transpose() << ", "
    //                   << (guess_from_self.so3().inverse() * guess_from_lo.so3()).log().norm();
    //         try_self = true;
    //     }
    // }

    // 阶段 5：配准并限制单帧修正。
    // [loc-map-match-dispatch]
    CloudPtr output_cloud(new PointCloudType);
    double fitness_score = 0;
    SE3 current_pose_esti = guess_from_lo;
    bool loc_success_lo, loc_success_self, loc_success_dr;
    loc_success_lo = loc_success_self = loc_success_dr = false;
    bool loc_success = false;

    // 按本帧 LO 外推初值加载地图；下方的 DR/self 试探分支当前被注释。
    profiling::Stopwatch map_load_profile_timer(profiling::ComputeProfilingEnabled());
    map_->LoadOnPose(guess_from_lo);
    if (options_.runtime_dtc) {
        if (const auto complete = map_->CheckTrackingCoverage(guess_from_lo)) {
            options_.runtime_dtc->ObserveCoverage(*complete);
        }
    }
    frame_profiling_.map_load = map_load_profile_timer.Stop();

    // 仅替换健康跟踪的 NDT 源。地图验收、ICP、原始快照、LIO 和完整发布云均保留原输入。
    profiling::Stopwatch implement_timer(profiling::ComputeProfilingEnabled());
    ImplementEchoFilter::Decision echo;
    if (implement_filter_.Enabled()) {
        if (match_fail_count_ || !last_match_stats_.success || !lo_pose_assigned) {
            echo.reason = "not_tracking";
            implement_filter_.Reset();
        } else if (echo_frame.health_generation != lio_health_generation_.load() ||
                   !(std::abs(echo_frame.stamp - current_time) <= 0.05)) {
            echo.reason = "stale_frame";
            implement_filter_.Reset();
        } else {
            echo = implement_filter_.Apply(input, echo_frame);
        }
    }
    frame_profiling_.implement_filter = implement_timer.Stop();
    const auto match_start = std::chrono::steady_clock::now();
    loc_success_lo = Localize(current_pose_esti, fitness_score, input, output_cloud, false, echo.cloud,
                              degraded_ndt_limit, options_.runtime_dtc.get());
    frame_profiling_.tracking_match_sec =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - match_start).count();
    double score_lo = fitness_score;

    SE3 res_of_lo = current_pose_esti;
    // [loc-map-match-dispatch]
    SE3 res_of_dr = current_pose_esti;
    SE3 res_of_self = current_pose_esti;
    double score_dr = 0;

    // 先尝试外部预测，最后用自身
    // if (try_dr) {
    //     /// 尝试DR外推的pose
    //     res_of_dr = guess_from_dr;
    //     loc_success_dr = Localize(res_of_dr, score_dr, input, output_cloud);
    //     if (score_dr > (fitness_score - 0.1)) {
    //         current_pose_esti = res_of_dr;
    //         fitness_score = score_dr;
    //         LOG(INFO) << "take dr guess: " << current_pose_esti.translation().transpose()
    //                   << " , confidence: " << score_dr << ", v_norm: " << current_vel_b_.norm();
    //     }
    // }

    // 用纯激光定位有点太抖了，加一些权重
    Vec6d delta = (guess_from_lo.inverse() * current_pose_esti).log();
    SE3 esti_balanced = guess_from_lo * SE3::exp(delta * 0.1);
    current_pose_esti = esti_balanced;

    // double score_self = 0;
    // if (try_self) {
    //     /// 尝试自身外推的pose
    //     LOG(INFO) << "localize with extrap";

    //     res_of_self = guess_from_self;
    //     loc_success_self = Localize(res_of_self, score_self, input, output_cloud);

    //     // 避免分值接近但长时间采信自身预测，此处更相信外部预测源
    //     if (score_self > (fitness_score + 0.1)) {
    //         current_pose_esti = res_of_self;
    //         fitness_score = score_self;
    //         LOG(INFO) << "take self guess: " << current_pose_esti.translation().transpose()
    //                   << " , confidence: " << score_self;
    //     }
    // }

    // 以下 LO 与 DR 双初值比较逻辑当前未启用。
    // if (try_dr && (res_of_lo.translation() - res_of_dr.translation()).head<2>().norm() > 0.2 &&
    //     fabs(score_lo - score_dr) < 0.2 && score_lo < 1.2) {
    //     LOG(WARNING) << "判定激光定位进入退化状态，现在会使用DR递推pose而不是激光定位位置";
    //     current_pose_esti = guess_from_dr;
    // }

    if (options_.force_2d_) {
        PoseRPYD RPYXYZ = math::SE3ToRollPitchYaw(current_pose_esti);
        RPYXYZ.roll = 0;
        RPYXYZ.pitch = 0;
        RPYXYZ.z = 0;
        current_pose_esti = math::XYZRPYToSE3(RPYXYZ);
    }

    // if (options_.with_height_) {
    //     current_pose_esti.translation()[2] = map_height_;
    //     LOG(INFO) << "adjust current pose to : " << current_pose_esti.translation().transpose();
    // }

    // 阶段 6：验证匹配并决定恢复。
    current_score_ = fitness_score;
    double delta_rel_abs_pose = 0;
    double raw_motion_error = 0.;
    bool raw_motion_rejected = false;
    bool lidar_loc_odom_valid = true;

    if (loc_success_lo || loc_success_self || loc_success_dr) {
        loc_success = true;
    } else {
        if (!profiling::ReduceNonessentialOverhead()) {
            LOG(INFO) << "event=LOC_MATCH_UNSUCCESSFUL 当前定位匹配未成功";
        }
    }

    // [loc-tracking-acceptance]
    if (loc_success) {
        // 使用平滑前的原始配准解验证，避免 0.1 平滑掩盖大幅修正。
        lidar_loc_odom_valid = CheckLidarOdomValid(res_of_lo, delta_rel_abs_pose);
        // 上一帧输出混合了 90% 的预测。另用两次原始解检查运动，防止跳到邻近结构后
        // 恰好贴近漂移的预测、绕过单帧检查。拒绝时维持上一次可信关系。
        if (lidar_loc_odom_valid && lo_pose_assigned &&
            !raw_motion_guard_.Consistent(res_of_lo, current_lo_pose_, raw_motion_error)) {
            lidar_loc_odom_valid = false;
            raw_motion_rejected = true;
            LOG(WARNING) << "event=LOC_RAW_MOTION_REJECTED 原始地图匹配与里程计运动不一致"
                         << " sensor_stamp_ns=" << std::llround(current_time * 1e9)
                         << " raw_motion_error_m=" << raw_motion_error
                         << " limit_m=" << RawMotionGuard::kMaxDisagreementM;
        }
        loc_success = lidar_loc_odom_valid;
    }
    if (loc_success && options_.enable_relocalization_map_consistency_) {
        // 局部 NDT 高分不能证明整帧与地图一致；复用验证地图并限制检查量。
        const auto consistency = EvaluateRelocalizationMapConsistency(
            input, current_pose_esti, 0, options_.relocalization_min_overlap_ratio_, 2000,
            diagnostics::SelectOverlapGate(diagnostics::MatchPhase::kTracking, options_.tracking_map_overlap_check_enabled_),
            diagnostics::MatchPhase::kTracking);
        ApplyMapConsistencyResult(consistency);
        loc_success = consistency.passed;
    }
    if (loc_success && lo_pose_assigned) raw_motion_guard_.Accept(res_of_lo, current_lo_pose_);
    if (loc_success && lo_pose_assigned && lidar_loc_odom_valid && lio_confirmation_healthy_.load() &&
        last_match_stats_.map_consistency_evaluated && last_match_stats_.map_consistency_passed &&
        last_match_stats_.map_overlap_ratio >= options_.relocalization_min_overlap_ratio_ &&
        fitness_score >= options_.min_tracking_confidence_) {
        recovery_odometry_.Anchor(current_time, res_of_lo, lio_health_generation_.load());
    }
    // [loc-tracking-acceptance]
    last_match_stats_.success = loc_success;
    // 在失败回退前记录实际检查的位姿；保存和地图裁剪由写入器负责。
    const char* rejection_reason = loc_success ? "accepted" : !lidar_loc_odom_valid ? "raw_odometry_disagreement" :
        last_match_stats_.map_consistency_evaluated ? last_match_stats_.map_rejection_reason : last_match_stats_.registration_reason;
    const auto rejection_stamp_ns = static_cast<std::int64_t>(std::llround(current_timestamp_ * 1e9));
    const auto tracking_gate = diagnostics::SelectOverlapGate(
        diagnostics::MatchPhase::kTracking, options_.tracking_map_overlap_check_enabled_);
    const auto observation = overlap_observer_.Observe(
        loc_success, last_match_stats_.map_consistency_evaluated, tracking_gate,
        last_match_stats_.map_overlap_ratio, options_.relocalization_min_overlap_ratio_, rejection_stamp_ns,
        std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count());
    const auto make_frame = [&]() {
        using Recorder = diagnostics::MatchFailureRecorder;
        Recorder::Frame frame;
        frame.sensor_stamp_ns = rejection_stamp_ns;
        frame.accepted = loc_success;
        frame.guess = EvidencePose(guess_from_lo);
        frame.ndt = EvidencePose(res_of_lo);
        frame.check = EvidencePose(current_pose_esti);
        frame.pose_available = {{true,last_match_stats_.registration_pose_available,
                                last_match_stats_.map_consistency_evaluated}};
        std::snprintf(frame.rejection_reason.data(),frame.rejection_reason.size(),"%s",rejection_reason);
        frame.evaluated = last_match_stats_.map_consistency_evaluated;
        frame.validation_stride = std::max<std::size_t>(1, (input->size() + 1999) / 2000);
        frame.validation_points = last_match_stats_.map_consistency_points;
        frame.overlap = last_match_stats_.map_overlap_ratio;
        frame.overlap_check_enabled = options_.tracking_map_overlap_check_enabled_;
        frame.inside_xy = last_match_stats_.map_inside_xy_ratio;
        frame.inside_xyz = last_match_stats_.map_inside_xyz_ratio;
        frame.gravity_cos = last_match_stats_.map_gravity_alignment_cos;
        frame.min_overlap = options_.relocalization_min_overlap_ratio_;
        frame.min_inside_xy = options_.relocalization_min_inside_xy_ratio_;
        frame.min_gravity_cos = last_match_stats_.map_min_gravity_alignment_cos;
        frame.nearest_neighbor_distance_m = options_.relocalization_nearest_neighbor_distance_;
        frame.bounds_margin_m = options_.relocalization_bounds_margin_;
        frame.confidence = fitness_score;
        frame.min_confidence = options_.min_tracking_confidence_;
        frame.iterations = last_match_stats_.iterations;
        frame.ndt_metrics_available = last_match_stats_.ndt_metrics_available;
        frame.ndt_converged = last_match_stats_.ndt_converged;
        frame.ndt_numerical_failure = last_match_stats_.ndt_numerical_failure;
        frame.ndt_transform_finite = last_match_stats_.ndt_transform_finite;
        frame.ndt_confidence_finite = last_match_stats_.ndt_confidence_finite;
        frame.ndt_max_iterations = last_match_stats_.ndt_max_iterations;
        frame.ndt_epsilon = last_match_stats_.ndt_epsilon;
        frame.raw_odom_valid = lidar_loc_odom_valid;
        frame.raw_odom_delta = delta_rel_abs_pose;
        if (frame.evaluated) {
            frame.reason = frame.inside_xy < frame.min_inside_xy ? Recorder::Reason::kBounds :
                frame.overlap_check_enabled && frame.overlap < frame.min_overlap ? Recorder::Reason::kOverlap : Recorder::Reason::kGravity;
        } else frame.reason = lidar_loc_odom_valid ? Recorder::Reason::kRegistration : Recorder::Reason::kOdometry;
        frame.observation_streak_frames = observation.streak_frames;
        frame.observation_streak_seconds = observation.streak_seconds;
        frame.observation_total_low_frames = observation.total_low_frames;
        frame.observation_capture_suppressed = observation.capture_suppressed;
        return frame;
    };
    bool snapshot_admitted = false;
    if (match_failure_recorder_) {
        match_failure_recorder_->ObserveTracking(loc_success);
        if (!loc_success) snapshot_admitted = match_failure_recorder_->Capture(EvidenceCloud(input), make_frame());
    }
    bool observation_admitted = false;
    if (observation.capture_due && overlap_observation_recorder_)
        observation_admitted = overlap_observation_recorder_->Capture(EvidenceCloud(input), make_frame());
    if (implement_filter_.Enabled() && (++implement_observations_ == 1 ||
        implement_observations_ % 20 == 0 || !loc_success || observation_admitted ||
        profiling::ComputeProfilingEnabled())) {
        LOG(INFO) << "event=LOC_IMPLEMENT_FILTER 前雷达作业装置回波判别 sensor_stamp_ns=" << rejection_stamp_ns
                  << " mode=" << implement_filter_.Mode() << " reason=" << echo.reason
                  << " mechanism=" << echo.mechanism << " model_hits=" << echo.model_hits
                  << " predicted_support=" << echo.predicted_support << " added_support=" << echo.added_support
                  << " angle_age_s=" << echo_frame.inputs.angles_age
                  << " steering_age_s=" << echo_frame.inputs.steering_age
                  << " source_points=" << input->size() << " candidates=" << echo.candidates
                  << " supported=" << echo.supported << " removed=" << echo.removed
                  << " background_matches=" << echo.background_matches << " background_tests=" << echo.background_tests
                  << " background_gain_m=" << echo.background_gain_m
                  << " travel_m=" << echo.travel << " dt_sec=" << echo.dt
                  << " ndt_points=" << frame_profiling_.ndt_input_points
                  << " accepted=" << loc_success
                  << " removed_mask_lsb=" << ((snapshot_admitted || observation_admitted) ? echo.RemovedMask() : "-");
    }
    if (!loc_success) implement_filter_.Reset();
    if (observation.log_due) {
        LOG(WARNING) << "event=LOC_TRACKING_LOW_OVERLAP 跟踪帧已接受，低重合率仅作观察，不触发故障"
                     << " accepted=1 map_checked=1 map_overlap_check_enabled=0"
                     << " sensor_stamp_ns=" << rejection_stamp_ns
                     << " map_overlap=" << last_match_stats_.map_overlap_ratio
                     << " map_min_overlap=" << options_.relocalization_min_overlap_ratio_
                     << " observation_streak_frames=" << observation.streak_frames
                     << " observation_streak_sec=" << observation.streak_seconds
                     << " observation_total_low_frames=" << observation.total_low_frames
                     << " observation_capture_suppressed=" << observation.capture_suppressed
                     << " observation_capture_due=" << observation.capture_due
                     << " observation_capture_admitted=" << observation_admitted
                     << " observation_recorder_present=" << bool(overlap_observation_recorder_);
    }
    if (loc_success) {
        match_fail_count_ = 0;
        last_timestamp_ = current_timestamp_;  // 成功时，更新上一时刻激光定位时间
    } else {
        current_score_ = fitness_score;
        LOG(WARNING) << "event=LOC_MATCH_FAILED 激光定位匹配失败 score: " << current_score_
                     << ", rejection_reason=" << rejection_reason
                     << ", registration_reason=" << last_match_stats_.registration_reason
                     << ", sensor_stamp_ns=" << rejection_stamp_ns
                     << ", min_confidence=" << last_match_stats_.min_confidence
                     << ", ndt_metrics_available=" << last_match_stats_.ndt_metrics_available
                     << ", ndt_converged=" << last_match_stats_.ndt_converged
                  << " ndt_numerical_failure=" << last_match_stats_.ndt_numerical_failure
                     << ", ndt_max_iterations=" << last_match_stats_.ndt_max_iterations
                     << ", ndt_epsilon=" << last_match_stats_.ndt_epsilon
                     << ", ndt_budget_exhausted=" << last_match_stats_.NdtBudgetExhausted()
                     << ", ndt_transform_finite=" << last_match_stats_.ndt_transform_finite
                     << ", ndt_confidence_finite=" << last_match_stats_.ndt_confidence_finite
                     << ", snapshot_recorder_present=" << bool(match_failure_recorder_)
                     << ", snapshot_capture_admitted=" << snapshot_admitted
                     << ", ndt_point_limit=" << frame_profiling_.ndt_point_limit
                     << ", ndt_input_points=" << frame_profiling_.ndt_input_points
                     << ", ndt_retry=" << frame_profiling_.ndt_retry
                     << ", consecutive_rejected_matches=" << match_fail_count_ + 1
                     << ", lost_frame_threshold=" << options_.relocalization_lost_frame_threshold_
                     << ", iterations=" << last_match_stats_.iterations
                     << ", raw_odom_valid=" << lidar_loc_odom_valid
                     << ", raw_odom_delta=" << delta_rel_abs_pose
                     << ", raw_odom_limit=" << options_.lidar_loc_odom_th_
                     << ", raw_motion_rejected=" << raw_motion_rejected
                     << ", raw_motion_error_m=" << raw_motion_error
                     << ", raw_motion_limit_m=" << RawMotionGuard::kMaxDisagreementM
                     << ", map_checked=" << last_match_stats_.map_consistency_evaluated
                     << ", map_overlap=" << last_match_stats_.map_overlap_ratio
                     << ", map_overlap_check_enabled=" << options_.tracking_map_overlap_check_enabled_
                     << ", map_points=" << last_match_stats_.map_consistency_points
                     << ", map_inside_xy=" << last_match_stats_.map_inside_xy_ratio
                     << std::setprecision(17) << ", map_gravity_cos=" << last_match_stats_.map_gravity_alignment_cos
                     << ", map_min_inside_xy=" << options_.relocalization_min_inside_xy_ratio_
                     << ", map_min_overlap=" << options_.relocalization_min_overlap_ratio_
                     << ", map_min_gravity_cos=" << last_match_stats_.map_min_gravity_alignment_cos;
        // [loc-rejected-match-fallback]
        ++match_fail_count_;
        // 拒绝 NDT 结果后退回激光里程计初值，必要时启动全局重定位。
        current_pose_esti = guess_from_lo;
        if (RelocalizationReady() &&
            match_fail_count_ >= options_.relocalization_lost_frame_threshold_) {
            overlap_observer_.ResetContinuity();
            loc_inited_ = false;
            if (global_relocalizer_) global_relocalizer_->ResetQuery();
            pending_relocalization_ = PendingRelocalization{};
            relocalization_hypotheses_.clear();
            LOG(WARNING) << "GLOBAL_RELOCALIZATION[" << relocalization_backend_name_
                         << "] event=LOC_TRACKING_LOST 激光定位跟踪丢失 consecutive_rejected_matches=" << match_fail_count_
                         << "，已达到连续匹配拒绝阈值";
            std::ostringstream message;
            message << "激光定位连续 " << match_fail_count_
                    << " 帧匹配被拒绝，跟踪已丢失，开始全局重定位";
            debug_event::Emit(message.str());
            relocalization_event_active_ = true;
        }
        // [loc-rejected-match-fallback]
    }

    // 阶段 7：更新位姿与定位状态。
    current_abs_pose_ = current_pose_esti;
    // 位姿与里程计时刻保持配对，包括退回 LO 初值的帧。
    last_abs_pose_ = current_pose_esti;
    last_lo_pose_ = current_lo_pose_;
    last_lo_pose_set_ = current_lo_pose_set_;
    last_dr_pose_ = current_dr_pose_;
    last_dr_pose_set_ = current_dr_pose_set_;

    // 确定激光定位是否满足平滑性要求
    Vec3d dpred = current_abs_pose_.translation() - guess_from_self.translation();
    if (fabs(dpred[0]) < 0.5 && fabs(dpred[1]) < 0.5 &&
        (current_abs_pose_.so3().inverse() * guess_from_self.so3()).log().norm() < 2.0 * M_PI / 180.0) {
        localization_result_.lidar_loc_smooth_flag_ = true;
    } else {
        localization_result_.lidar_loc_smooth_flag_ = false;
    }

    if (options_.motion_validation_ && loc_success && loc_inited_) {
        const bool trusted = motion_ready && lidar_loc_odom_valid && current_lo_pose_set_ &&
            lio_confirmation_healthy_.load() && lo_reliable_ && localization_result_.lidar_loc_smooth_flag_ &&
            last_match_stats_.map_consistency_evaluated && last_match_stats_.map_consistency_passed &&
            last_match_stats_.map_overlap_ratio >= options_.relocalization_min_overlap_ratio_ &&
            fitness_score >= options_.min_tracking_confidence_;
        const Vec3d rear = current_abs_pose_ * motion_lever;
        motion_history_.ObserveTracking(current_timestamp_, rear.x(), rear.y(), trusted);
    }
    localization_result_.lidar_loc_odom_reliable_ = lo_reliable_;
    localization_result_.is_parking_ = false;

    // if (ui_) {
    //     ui_->UpdatePredictPose(guess_from_lo);
    // }

    {
        UL lock(result_mutex_);
        localization_result_.timestamp_ = current_timestamp_;
        localization_result_.confidence_ = fitness_score;
        // [loc-tracking-status]
        if (!loc_inited_) {
            localization_result_.lidar_loc_valid_ = false;
            localization_result_.status_ = LocalizationStatus::INITIALIZING;
        } else if (loc_success && lidar_loc_odom_valid) {
            localization_result_.lidar_match_stamp_ = current_timestamp_;
            localization_result_.lidar_match_started_steady_ns_ = current_match_started_steady_ns_;
            localization_result_.lidar_loc_valid_ = true;
            localization_result_.status_ = LocalizationStatus::GOOD;
        } else {
            localization_result_.lidar_loc_valid_ = false;
            localization_result_.status_ = LocalizationStatus::FOLLOWING_DR;
            localization_result_.transient_match_rejection_ = !loc_success &&
                last_match_stats_.NdtBudgetExhausted() && last_match_stats_.ndt_transform_finite &&
                last_match_stats_.ndt_confidence_finite && std::isfinite(fitness_score) &&
                fitness_score >= options_.min_tracking_confidence_ &&
                last_match_stats_.registration_reason != nullptr &&
                std::string(last_match_stats_.registration_reason) == "ndt_not_converged";
        }
        // [loc-tracking-status]

        localization_result_.lidar_loc_odom_delta_ = delta_rel_abs_pose;
        localization_result_.lidar_loc_odom_error_normal_ = lidar_loc_odom_valid;
        localization_result_.pose_ = current_pose_esti;
    }

    LOG_EVERY_N(INFO, 10) << "LIDAR_LOC_AUDIT"
                          << " timestamp=" << current_timestamp_
                          << " guess_xyz=[" << guess_from_lo.translation().transpose() << "]"
                          << " ndt_xyz=[" << res_of_lo.translation().transpose() << "]"
                          << " balanced_xyz=[" << current_pose_esti.translation().transpose() << "]"
                          << " confidence=" << fitness_score
                          << " iterations=" << last_match_stats_.iterations
                          << " map_checked=" << last_match_stats_.map_consistency_evaluated
                          << " map_overlap=" << last_match_stats_.map_overlap_ratio
                          << " map_overlap_check_enabled=" << options_.tracking_map_overlap_check_enabled_
                          << std::setprecision(17)
                          << " map_gravity_cos=" << last_match_stats_.map_gravity_alignment_cos
                          << " map_min_gravity_cos=" << last_match_stats_.map_min_gravity_alignment_cos
                          << " loc_success_lo=" << loc_success_lo
                          << " loc_success=" << loc_success
                          << " odom_valid=" << lidar_loc_odom_valid
                          << " odom_delta=" << delta_rel_abs_pose
                          << " smooth=" << localization_result_.lidar_loc_smooth_flag_
                          << " published_valid=" << localization_result_.lidar_loc_valid_;

    profiling::Stopwatch state_update_profile_timer(profiling::ComputeProfilingEnabled());
    UpdateState(input);
    frame_profiling_.state_update = state_update_profile_timer.Stop();

    // 阶段 8：更新动态图层与恢复记录。
    // 当前条件是定位成功、距离或时间间隔达标、分数达标；此处没有启用 RTK 比较。
    bool score_cond = current_score_ > options_.update_lidar_loc_score_;

    profiling::Stopwatch dynamic_map_profile_timer(profiling::ComputeProfilingEnabled());
    if (options_.update_dynamic_cloud_ && loc_success &&
        (((current_pose_esti.translation() - last_dyn_upd_pose_.pose_.translation()).norm() >
          options_.update_kf_dis_) ||
         fabs(current_time - last_dyn_upd_pose_.timestamp_) > options_.update_kf_time_)) {
        if (score_cond /*  || update_cache_dis_ < options_.max_update_cache_dis_ */) {
            // LOG(INFO) << "passing through z filter, input:" << input->size();
            pcl::PassThrough<PointType> pass;
            pass.setInputCloud(input);

            pass.setFilterFieldName("z");
            pass.setFilterLimits(0.5, options_.filter_z_max_);

            CloudPtr input_z_filter(new PointCloudType());
            pass.filter(*input_z_filter);

            if (!input_z_filter->empty()) {
                CloudPtr cloud_t(new PointCloudType());
                pcl::transformPointCloud(*input_z_filter, *cloud_t, current_pose_esti.matrix());

                // 以现在的scan来更新地图
                map_->UpdateDynamicCloud(cloud_t, true);

                last_dyn_upd_pose_.timestamp_ = current_time;
                last_dyn_upd_pose_.pose_ = current_pose_esti;
            }
        }
    }
    frame_profiling_.dynamic_map = dynamic_map_profile_timer.Stop();

    if (lidar_loc_pose_queue_.empty()) {
        lidar_loc_pose_queue_.emplace_back(current_time, current_abs_pose_);
    } else if (current_time > lidar_loc_pose_queue_.back().timestamp_) {
        lidar_loc_pose_queue_.emplace_back(current_time, current_abs_pose_);
    }

    while (lidar_loc_pose_queue_.size() > 1000) {
        lidar_loc_pose_queue_.pop_front();
    }

    ave_scores_.emplace_back(current_score_);
    while (ave_scores_.size() > 20) {
        ave_scores_.pop_front();
    }

    // 保存本帧恢复位姿；文件无法打开时跳过写入。
    profiling::Stopwatch recover_pose_profile_timer(profiling::ComputeProfilingEnabled());
    recover_pose_out_.open(options_.recover_pose_path_);
    if (recover_pose_out_) {
        Vec3d t = current_pose_esti.translation();
        Quatd q = current_pose_esti.unit_quaternion();
        recover_pose_out_ << t[0] << " " << t[1] << " " << t[2] << " " << q.x()
                          << " " << q.y() << " " << q.z() << " " << q.w();
        recover_pose_out_.close();
    }
    frame_profiling_.recover_pose_io = recover_pose_profile_timer.Stop();
}

bool LidarLoc::CheckLidarOdomValid(const SE3& current_pose_esti, double& delta_posi) {
    delta_posi = ((last_lo_pose_.inverse() * current_lo_pose_).translation() -
                  (last_abs_pose_.inverse() * current_pose_esti).translation())
                     .head(2)
                     .norm();

    bool valid = true;

    if (delta_posi > options_.lidar_loc_odom_th_ && last_lo_pose_set_) {
        LOG(INFO) << "event=LOC_REL_ABS_DELTA 相对与绝对定位位移差 delta=" << delta_posi;
        LOG(INFO) << "激光里程计相对位姿 pose: " << last_lo_pose_.translation().transpose() << " "
                  << current_lo_pose_.translation().transpose() << " "
                  << (last_lo_pose_.inverse() * current_lo_pose_).translation().transpose();
        LOG(INFO) << "激光定位计算相对位姿 pose: " << last_abs_pose_.translation().transpose() << " "
                  << current_pose_esti.translation().transpose() << " "
                  << (last_abs_pose_.inverse() * current_pose_esti).translation().transpose();
        UL lock(lo_pose_mutex_);
        lo_reliable_ = false;
        lo_reliable_cnt_ = 10;
        valid = false;
    }

    return valid;
}

bool LidarLoc::Localize(SE3& pose, double& confidence, CloudPtr input, CloudPtr output, bool use_rough_res,
                        const CloudPtr& tracking_source, std::size_t degraded_ndt_limit, dtc::RuntimeDtc* match_dtc) {
    // 阶段 1：准备目标与初值。
    // 只限制常规跟踪。连续拒绝次数在里程计及地图验收后更新，也覆盖 NDT 收敛但验收失败。
    const bool tracking = loc_inited_ && !use_rough_res;
    frame_profiling_.ndt_retry = tracking && match_fail_count_ > 0;
    frame_profiling_.ndt_point_limit = tracking
        ? compute_budget_.TrackingNdtPointLimit(degraded_ndt_limit, frame_profiling_.ndt_retry) : 0;
    Eigen::Matrix4f trans;
    bool loc_success = false;
    Eigen::Matrix4f guess_pose = pose.matrix().cast<float>();
    last_match_stats_ = MatchStats{};
    last_match_stats_.active_map_chunks = map_ ? map_->NumActiveChunks() : 0;
    last_match_stats_.min_confidence = loc_inited_ ? options_.min_tracking_confidence_ : options_.min_init_confidence_;

    if (!profiling::ReduceNonessentialOverhead()) {
        LOG(INFO) << "event=LOC_MATCH_GUESS 定位匹配初值 pose=" << pose.translation().transpose();
    }

    if (!pcl_ndt_ || pcl_ndt_->getInputTarget() == nullptr) {
        last_match_stats_.registration_reason = "ndt_target_unavailable";
        LOG(INFO) << "event=LOC_TARGET_EMPTY 定位目标点云为空，跳过匹配";
        return false;
    }

    // 阶段 2：执行 NDT 并检查基础结果。
    // 仅正常跟踪调用传入监视器，目标为空而跳过的帧不能充当恢复证据。
    if (match_dtc) match_dtc->BeginMatch(std::chrono::steady_clock::now());
    UL lock(match_mutex_);
    NDTType::Ptr ndt = nullptr;

    if (use_rough_res) {
        ndt = pcl_ndt_rough_;
    } else {
        ndt = pcl_ndt_;
    }

    const CloudPtr& source = tracking_source ? tracking_source : input;
    const auto ndt_input = SampleSpatiallyBalanced(source, frame_profiling_.ndt_point_limit, true);
    frame_profiling_.ndt_input_points = ndt_input->size();
    ndt->setInputSource(ndt_input);
    profiling::Stopwatch ndt_profile_timer(profiling::ComputeProfilingEnabled());
    ndt->align(*output, guess_pose);
    AccumulateTiming(frame_profiling_.ndt_align, ndt_profile_timer.Stop());
    ++frame_profiling_.ndt_calls;
    trans = ndt->getFinalTransformation();
    confidence = ndt->getTransformationProbability();
    last_match_stats_.confidence = confidence;
    last_match_stats_.iterations = ndt->getFinalNumIteration();
    last_match_stats_.ndt_metrics_available = true;
    last_match_stats_.ndt_converged = ndt->hasConverged();
    last_match_stats_.ndt_numerical_failure = ndt->hasNumericalFailure();
    last_match_stats_.ndt_transform_finite = trans.allFinite();
    last_match_stats_.ndt_confidence_finite = std::isfinite(confidence);
    last_match_stats_.ndt_max_iterations = ndt->getMaximumIterations();
    last_match_stats_.ndt_epsilon = ndt->getTransformationEpsilon();

    // [loc-ndt-acceptance]
    const double confidence_threshold =
        loc_inited_ ? options_.min_tracking_confidence_ : options_.min_init_confidence_;
    loc_success = !ndt->hasNumericalFailure() && ndt->hasConverged() && std::isfinite(confidence) && trans.allFinite() &&
                  confidence >= confidence_threshold;
    last_match_stats_.registration_reason = ndt->hasNumericalFailure() ? "ndt_numerical_failure" :
        !trans.allFinite() ? "ndt_transform_nonfinite" :
        !std::isfinite(confidence) ? "ndt_confidence_nonfinite" :
        !ndt->hasConverged() ? "ndt_not_converged" :
        confidence < confidence_threshold ? "ndt_confidence_below_threshold" : "accepted";
    // [loc-ndt-acceptance]

    // 阶段 3：执行可选 ICP 微调。
    if (options_.enable_icp_adjust_ && loc_inited_ && loc_success) {
        profiling::Stopwatch icp_adjust_profile_timer(
            profiling::ComputeProfilingEnabled());
        Eigen::Matrix4f adjust_trans;
        CloudPtr input_voxel(new PointCloudType);
        pcl::VoxelGrid<PointType> voxel_icp;

        double ls = 0.2;
        voxel_icp.setLeafSize(ls, ls, ls);
        voxel_icp.setInputCloud(input);
        voxel_icp.filter(*input_voxel);
        pcl_icp_->setInputSource(input_voxel);
        Timer::Evaluate([&]() { pcl_icp_->align(*output, trans); }, "pcl_icp adjust",
                        !profiling::ReduceNonessentialOverhead());
        adjust_trans = pcl_icp_->getFinalTransformation();

        Eigen::Matrix3f rotation_diff = trans.block<3, 3>(0, 0).transpose() * adjust_trans.block<3, 3>(0, 0);
        Eigen::AngleAxisf angle_axis(rotation_diff);
        float a = angle_axis.angle();
        float d = (trans.block<3, 1>(0, 3) - adjust_trans.block<3, 1>(0, 3)).norm();
        if (!profiling::ReduceNonessentialOverhead()) {
            LOG(INFO) << "event=LOC_ICP_CORRECTION ICP 校正量 d: " << d << ", a: " << a;
        }

        if (pcl_icp_->hasConverged() && std::fabs(d) <= 0.05 && std::fabs(a) <= 0.05) {
            if (!profiling::ReduceNonessentialOverhead()) {
                LOG(INFO) << "event=LOC_ICP_APPLIED 已应用 ICP 校正变换";
            }
            trans = adjust_trans;
        }
        AccumulateTiming(frame_profiling_.icp_adjust,
                         icp_adjust_profile_timer.Stop());
    }

    // 阶段 4：写回候选位姿与统计。
    Vec3d t_3d = pose.translation();
    if (trans.allFinite()) {
        Eigen::Matrix3d rot = trans.block<3, 3>(0, 0).cast<double>();
        Quatd q_3d = Quatd(rot);
        t_3d = trans.block<3, 1>(0, 3).cast<double>();
        if (q_3d.norm() > 1e-9 && q_3d.coeffs().allFinite()) {
            q_3d.normalize();
            pose = SE3(q_3d, t_3d);
            last_match_stats_.registration_pose_available = true;
        } else {
            loc_success = false;
            last_match_stats_.registration_reason = "ndt_rotation_invalid";
        }
    }

    if (!profiling::ReduceNonessentialOverhead()) {
        LOG(INFO) << "event=LOC_CONFIDENCE 定位匹配结果 confidence: " << confidence << ", t: " << t_3d.transpose()
                  << ", succ: " << loc_success;
    }
    last_match_stats_.success = loc_success;
    last_match_stats_.active_map_chunks = map_ ? map_->NumActiveChunks() : 0;
    if (match_dtc) match_dtc->EndMatch(std::chrono::steady_clock::now());

    return loc_success;
}

bool LidarLoc::CheckStatic(double timestamp) {
    if (parking_) {
        // if (current_vel_b_.norm() < common::options::lo::parking_speed) {
        // LOG(INFO) << "car is in static mode";
        static_count_++;
        if (static_count_ >= lo::parking_count) {
            static_count_ = 0;
            return false;
        }
        return true;
    } else {
        static_count_ = 0;
        return false;
    }
}

void LidarLoc::UpdateState(const CloudPtr& input) { last_timestamp_ = current_timestamp_; }

void LidarLoc::SetInitRltState() {
    UL lock(result_mutex_);
    localization_result_.confidence_ = 0.0;
    localization_result_.timestamp_ = current_timestamp_;
    localization_result_.lidar_loc_valid_ = false;
    localization_result_.status_ = LocalizationStatus::INITIALIZING;
}

bool LidarLoc::LocInited() {
    // UL lock( data_mutex_);
    return loc_inited_;
}

bool LidarLoc::AssignLOPose(double timestamp) {
    UL lock(lo_pose_mutex_);
    SE3 interp_pose;
    NavState best_match;
    // 缺少较新状态时可能外推，结果可能偏离实际位姿。
    // if (!lo_pose_queue_.empty()) {
    //     LOG(INFO) << "lo interp: " << timestamp << " " << lo_pose_queue_.back().timestamp_ << " "
    //               << lo_pose_queue_.back().pose_.translation().transpose();
    // }

    bool pose_interp_success = math::PoseInterp<NavState>(
        timestamp, lo_pose_queue_, [](const NavState& dr) { return dr.timestamp_; },
        [](const NavState& dr) { return dr.GetPose(); }, interp_pose, best_match, 5.0);

    if (pose_interp_success) {
        current_lo_pose_ = interp_pose;
        current_lo_pose_set_ = true;

        current_vel_b_ = best_match.GetRot().inverse() * best_match.GetVel();
        current_vel_ = best_match.GetVel();

        // if (options_.with_height_) {
        //     current_lo_pose_.translation()[2] = map_height_;
        // }

        return true;
    } else {
        current_lo_pose_set_ = false;
        return false;
    }
}

bool LidarLoc::AssignDRPose(double timestamp) {
    UL lock(dr_pose_mutex_);
    SE3 interp_pose;
    NavState best_match;
    bool pose_interp_success = math::PoseInterp<NavState>(
        timestamp, dr_pose_queue_, [](const NavState& dr) { return dr.timestamp_; },
        [](const NavState& dr) { return dr.GetPose(); }, interp_pose, best_match, 5.0);

    if (pose_interp_success) {
        parking_ = best_match.is_parking_;
        current_dr_pose_ = interp_pose;
        current_dr_pose_set_ = true;

        // if (options_.with_height_) {
        //     current_dr_pose_.translation()[2] = map_height_;
        // }

        return true;
    } else {
        parking_ = false;
        current_dr_pose_set_ = false;
        return false;
    }
}

void LidarLoc::Finish() {
    relocalization_channel_.reset();
    if (map_ && update_map_thread_.joinable()) {
        LOG(INFO) << "event=LOC_MAP_SAVING 正在保存地图";
        update_map_quit_ = true;
        update_map_thread_.join();

        // 永久保存时，再存储地图
        // [online-loc-map-save]
        if (options_.map_option_.policy_ == TiledMap::DynamicCloudPolicy::PERSISTENT &&
            options_.map_option_.save_dyn_when_quit_ && !has_set_pose_) {
            map_->SaveToBin(true);
            LOG(INFO) << "event=LOC_DYNAMIC_MAP_SAVED 动态地图已保存";
        }
        // [online-loc-map-save]
    }
}

}  // namespace lightning::loc
