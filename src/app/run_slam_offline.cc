#include <gflags/gflags.h>
#include <glog/logging.h>
#include <pcl/io/pcd_io.h>
#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <sstream>
#include <thread>

#include "common/options.h"
#include "common/pcd_io.h"
#include "core/backend/backend_pipeline.h"
#include "core/lio/laser_mapping.h"
#include "core/loop_closing/loop_closing.h"
#include "core/maps/map_frame.h"
#include "core/maps/map_manifest.h"
#include "core/maps/navigation_map_export.h"
#include "core/maps/tiled_map.h"
#include "io/yaml_io.h"
#include "ui/pangolin_window.h"
#include "utils/timer.h"
#include "wrapper/bag_io.h"
#include "wrapper/ros_utils.h"

DEFINE_string(input_bag, "", "input ROS2 bag");
DEFINE_string(config, "./config/default.yaml", "config yaml");
DEFINE_string(output_tum, "", "output LIO TUM trajectory; disabled when empty");
DEFINE_string(output_mapping_cache, "", "独立精修缓存目录（必须不存在，留空关闭）");
DEFINE_string(output_map_dir, "./data/new_map", "output tiled map directory");
DEFINE_string(output_global_map, "", "output global map PCD; default is output_map_dir/global.pcd");
DEFINE_string(output_frame_stats_csv, "", "output per-fused-frame multi-lidar statistics; disabled when empty");
DEFINE_string(output_backend_diagnostics, "",
              "backend diagnostics directory; default is output_map_dir/backend_diagnostics");
DEFINE_bool(backend_evaluation_only, false,
            "save trajectories and backend diagnostics but skip map/relocalization exports");
DEFINE_bool(wait_ui, true, "wait for the 3D UI window to close after offline processing");
DEFINE_int32(max_lidar_frames, 0, "stop after consuming this many fused lidar frames; disabled when <= 0");
DEFINE_double(playback_rate, 0.0,
              "pace bag callbacks by sensor time at this multiple of real time; disabled when <= 0");

namespace {

class InputPacer {
   public:
    explicit InputPacer(double playback_rate) : playback_rate_(playback_rate) {}

    void Wait(double sensor_time) {
        if (playback_rate_ <= 0.0 || sensor_time <= 0.0) return;
        if (!initialized_) {
            first_sensor_time_ = sensor_time;
            first_wall_time_ = std::chrono::steady_clock::now();
            initialized_ = true;
            return;
        }
        const double elapsed_sensor_time = sensor_time - first_sensor_time_;
        if (elapsed_sensor_time <= 0.0) return;
        const auto target = first_wall_time_ + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                                                   std::chrono::duration<double>(elapsed_sensor_time / playback_rate_));
        std::this_thread::sleep_until(target);
    }

   private:
    double playback_rate_ = 0.0;
    bool initialized_ = false;
    double first_sensor_time_ = 0.0;
    std::chrono::steady_clock::time_point first_wall_time_;
};

std::map<std::string, std::string> ReadBagTopicTypes(const std::string& bag_path) {
    std::map<std::string, std::string> types;
    const auto metadata_path = std::filesystem::path(bag_path) / "metadata.yaml";
    if (!std::filesystem::exists(metadata_path)) return types;
    try {
        const YAML::Node root = YAML::LoadFile(metadata_path.string());
        const YAML::Node topics = root["rosbag2_bagfile_information"]["topics_with_message_count"];
        if (!topics || !topics.IsSequence()) return types;
        for (const auto& item : topics) {
            const YAML::Node metadata = item["topic_metadata"];
            types[metadata["name"].as<std::string>()] = metadata["type"].as<std::string>();
        }
    } catch (const YAML::Exception& e) {
        LOG(WARNING) << "failed to parse rosbag metadata: " << e.what();
    }
    return types;
}

bool IsLivoxCustomMsg(const std::map<std::string, std::string>& types, const std::string& topic) {
    const auto it = types.find(topic);
    return it != types.end() && it->second == "livox_ros_driver2/msg/CustomMsg";
}

void OpenOutput(std::ofstream& stream, const std::string& path, const char* label) {
    if (path.empty()) return;
    const std::filesystem::path output_path(path);
    if (!output_path.parent_path().empty()) {
        std::filesystem::create_directories(output_path.parent_path());
    }
    stream.open(path);
    if (!stream.is_open()) throw std::runtime_error(std::string("failed to open ") + label + ": " + path);
}

void WriteTumPose(std::ofstream& stream, double timestamp, const lightning::SE3& pose, double& last_timestamp) {
    if (!stream.is_open() || timestamp <= 0.0 || timestamp <= last_timestamp) return;
    const auto q = pose.unit_quaternion();
    stream << std::fixed << std::setprecision(9) << timestamp << " " << std::setprecision(12)
           << pose.translation().x() << " " << pose.translation().y() << " " << pose.translation().z() << " "
           << q.x() << " " << q.y() << " " << q.z() << " " << q.w() << "\n";
    last_timestamp = timestamp;
}

std::string JoinIds(const std::vector<int>& ids) {
    std::ostringstream output;
    for (std::size_t i = 0; i < ids.size(); ++i) {
        if (i != 0) output << ';';
        output << ids[i];
    }
    return output.str();
}

bool SaveKeyframeTrajectoryTum(const std::vector<lightning::Keyframe::Ptr>& keyframes, const std::string& path,
                               bool use_lio_pose,
                               const lightning::map_frame::Metadata* map_metadata) {
    if (path.empty()) return true;
    std::ofstream tum(path);
    if (!tum.is_open()) {
        LOG(ERROR) << "failed to open keyframe trajectory: " << path;
        return false;
    }
    double last_timestamp = 0.0;
    int count = 0;
    for (const auto& kf : keyframes) {
        if (!kf) continue;
        const auto state = kf->GetState();
        if (state.timestamp_ <= 0.0 || state.timestamp_ <= last_timestamp) continue;
        const auto source_pose = use_lio_pose ? kf->GetLIOPose() : kf->GetOptPose();
        const auto pose = map_metadata
                              ? lightning::map_frame::TransformPose(*map_metadata, source_pose)
                              : source_pose;
        WriteTumPose(tum, state.timestamp_, pose, last_timestamp);
        ++count;
    }
    LOG(INFO) << "wrote " << count << " keyframe poses to " << path;
    return count > 0;
}

struct TimedPose {
    double timestamp = 0.0;
    lightning::SE3 pose;
};

bool SaveFrameTrajectoryTum(
    const std::vector<TimedPose>& frames, const std::string& path,
    const lightning::map_frame::Metadata* map_metadata) {
    if (path.empty()) return true;
    std::ofstream output(path);
    if (!output.is_open()) return false;
    double last_timestamp = 0.0;
    for (const auto& frame : frames) {
        const auto pose = map_metadata
                              ? lightning::map_frame::TransformPose(
                                    *map_metadata, frame.pose)
                              : frame.pose;
        WriteTumPose(output, frame.timestamp, pose, last_timestamp);
    }
    LOG(INFO) << "wrote " << frames.size() << " frame poses to " << path;
    output.close();
    return output.good() && !frames.empty();
}

// All poses here are raw IMU poses, before the optional ground-frame export.
// A completion marker is written last: a partial cache is never a valid input.
bool SaveMappingCache(const std::filesystem::path& dir, lightning::LaserMapping& lio,
                      const std::vector<lightning::Keyframe::Ptr>& frames,
                      const std::vector<TimedPose>& trajectory,
                      const std::shared_ptr<lightning::backend::BackendPipeline>& backend) {
    namespace fs = std::filesystem;
    if (!fs::create_directories(dir) || !fs::create_directory(dir / "clouds")) return false;
    fs::copy_file(FLAGS_config, dir / "mapping.yaml");
    const lightning::SE3 imu_from_primary(
        lightning::Quatd(lio.GetLidarToImuRotation()).normalized(), lio.GetLidarToImuTranslation());
    auto write_pose = [](std::ostream& out, const lightning::SE3& pose) {
        const auto q = pose.unit_quaternion();
        out << std::setprecision(17) << pose.translation().transpose() << ' '
            << q.x() << ' ' << q.y() << ' ' << q.z() << ' ' << q.w() << '\n';
    };
    std::ofstream extrinsic(dir / "imu_from_primary.txt");
    write_pose(extrinsic, imu_from_primary);
    extrinsic.close();
    if (!extrinsic || !SaveFrameTrajectoryTum(trajectory, (dir / "frames_lio.tum").string(), nullptr)) return false;
    std::ofstream front(dir / "keyframes_lio.tum"), opt(dir / "keyframes_opt.tum");
    std::ofstream hashes(dir / "clouds.sha256");
    std::map<unsigned long, std::size_t> rows;
    double tf = 0, to = 0;
    for (std::size_t i = 0; i < frames.size(); ++i) {
        const auto& kf = frames[i];
        if (!kf || !kf->GetCloud() || !rows.emplace(kf->GetID(), i).second) return false;
        const double stamp = kf->GetState().timestamp_;
        if (!(stamp > tf)) return false;
        WriteTumPose(front, stamp, kf->GetLIOPose(), tf);
        WriteTumPose(opt, stamp, kf->GetOptPose(), to);
        const auto cloud = lio.PrepareMapExportCloud(kf->GetCloud());
        const auto path = dir / "clouds" / (std::to_string(i) + ".pcd");
        if (!cloud || cloud->empty() || pcl::io::savePCDFileBinary(path.string(), *cloud) != 0) return false;
        hashes << lightning::map_manifest::FileSha256(path.string()) << "  clouds/" << i << ".pcd\n";
    }
    hashes.close();
    front.close();
    opt.close();
    std::ofstream loops(dir / "loops.txt");
    loops << "# history_row current_row accepted warranted tx ty tz qx qy qz qw (IMU)\n";
    if (backend) {
        for (const auto& d : backend->GetLoopResults()) {
            if (!d.candidate_found || !rows.count(d.history_keyframe_id) || !rows.count(d.current_keyframe_id)) continue;
            loops << rows.at(d.history_keyframe_id) << ' ' << rows.at(d.current_keyframe_id) << ' '
                  << d.accepted << ' ' << d.optimization_warranted << ' ';
            write_pose(loops, imu_from_primary * d.T_history_lidar_current_lidar * imu_from_primary.inverse());
        }
    }
    loops.close();
    if (!front || !opt || !loops || !hashes) return false;
    std::ofstream complete(dir / "complete.txt");
    complete << "v1 " << frames.size() << '\n';
    complete.close();
    return complete.good();
}

bool SaveCorrectedFrameTrajectoryTum(const std::vector<TimedPose>& frames,
                                     const std::vector<lightning::Keyframe::Ptr>& keyframes,
                                     const std::string& path,
                                     const lightning::map_frame::Metadata* map_metadata) {
    if (path.empty() || frames.empty() || keyframes.empty()) return false;
    std::vector<double> keyframe_times;
    std::vector<lightning::SE3> corrections;
    keyframe_times.reserve(keyframes.size());
    corrections.reserve(keyframes.size());
    for (const auto& keyframe : keyframes) {
        if (!keyframe) continue;
        keyframe_times.push_back(keyframe->GetState().timestamp_);
        corrections.push_back(keyframe->GetOptPose() * keyframe->GetLIOPose().inverse());
    }
    if (corrections.empty()) return false;

    std::ofstream output(path);
    if (!output.is_open()) return false;
    double last_timestamp = 0.0;
    std::size_t upper = 0;
    for (const auto& frame : frames) {
        while (upper < keyframe_times.size() && keyframe_times[upper] < frame.timestamp) ++upper;
        lightning::SE3 correction;
        if (upper == 0) {
            correction = corrections.front();
        } else if (upper >= keyframe_times.size()) {
            correction = corrections.back();
        } else {
            const std::size_t lower = upper - 1;
            const double duration = keyframe_times[upper] - keyframe_times[lower];
            const double ratio = duration > 1e-9
                                     ? std::clamp((frame.timestamp - keyframe_times[lower]) / duration, 0.0, 1.0)
                                     : 0.0;
            const lightning::Vec3d translation =
                (1.0 - ratio) * corrections[lower].translation() + ratio * corrections[upper].translation();
            const lightning::Quatd rotation = corrections[lower].unit_quaternion().slerp(
                ratio, corrections[upper].unit_quaternion());
            correction = lightning::SE3(rotation.normalized(), translation);
        }
        const auto source_pose = correction * frame.pose;
        const auto pose = map_metadata
                              ? lightning::map_frame::TransformPose(
                                    *map_metadata, source_pose)
                              : source_pose;
        WriteTumPose(output, frame.timestamp, pose, last_timestamp);
    }
    LOG(INFO) << "wrote " << frames.size() << " corrected frame poses to " << path;
    return true;
}

}  // namespace

/**
 * @brief 离线建图、优化并导出地图包。
 *
 * @par 主要流程
 * 1. <b>检查回放和导出参数</b>：要求输入 bag、输出目录和非负回放速率。
 * 2. <b>初始化前端与后端</b>：读取导出配置和输入话题，按模式创建后端及可选界面。
 * 3. <b>准备统计并定义消费操作</b>：打开输出文件；drain 缓存有效帧位姿并按游标分发新增关键帧。
 * 4. <b>注册 bag 输入回调</b>：建立回放节奏和按实际消息类型选择的 IMU/点云回调。
 * 5. <b>回放并等待最终优化</b>：回放后尝试 Flush/drain，并等待新后端的最终优化。
 * 6. <b>检查关键帧并导出地图</b>：拒绝空关键帧集；非仅后端评估模式下校验地面坐标后替换目录并导出点云/导航栅格。
 * 7. <b>导出轨迹和后端资料</b>：重写地图坐标一致的轨迹，按模式保存诊断、BTC 库、坐标元数据及清单。
 * 8. <b>汇总并退出</b>：打印耗时和帧统计，按需等待界面关闭。
 * @note drain 在退出标志置位后不再消费尾帧。目录替换后的保存失败可能留下部分产物；backend_evaluation_only 跳过地图包导出，不应将返回 0 等同于得到新地图。
 */
int main(int argc, char** argv) {
    // 阶段 1：检查回放和导出参数。
    google::InitGoogleLogging(argv[0]);
    FLAGS_colorlogtostderr = true;
    FLAGS_stderrthreshold = google::INFO;
    google::ParseCommandLineFlags(&argc, &argv, true);

    if (FLAGS_input_bag.empty()) {
        LOG(ERROR) << "input_bag is required";
        return 2;
    }
    if (FLAGS_output_map_dir.empty()) {
        LOG(ERROR) << "output_map_dir is required";
        return 2;
    }
    if (FLAGS_playback_rate < 0.0) {
        LOG(ERROR) << "playback_rate must be non-negative";
        return 2;
    }

    // 阶段 2：初始化前端与后端。
    using namespace lightning;

    LaserMapping lio;
    bool lio_initialized = false;
    Timer::Evaluate([&]() { lio_initialized = lio.Init(FLAGS_config); }, "Offline SLAM Initialization");
    if (!lio_initialized) {
        LOG(ERROR) << "failed to init lio";
        return 2;
    }

    YAML_IO yaml(FLAGS_config);
    const YAML::Node config_root = YAML::LoadFile(FLAGS_config);
    map_frame::ExportOptions map_export_options;
    map_manifest::ExportOptions manifest_options;
    std::string map_frame_error;
    if (!map_frame::ReadExportOptions(
            config_root, map_export_options, map_frame_error) ||
        !map_manifest::ReadExportOptions(config_root, manifest_options, map_frame_error)) {
        LOG(ERROR) << map_frame_error;
        return 2;
    }
    const bool with_ui = yaml.GetValue<bool>("system", "with_ui");
    const bool with_backend = yaml.GetValue<bool>("system", "with_loop_closing");
    const backend::BackendMode backend_mode =
        with_backend ? backend::ReadBackendMode(FLAGS_config) : backend::BackendMode::kDisabled;
    std::shared_ptr<backend::BackendPipeline> new_backend;
    std::shared_ptr<LoopClosing> legacy_backend;
    if (backend_mode == backend::BackendMode::kBaBtcHba ||
        backend_mode == backend::BackendMode::kBaSolidHba) {
        new_backend = std::make_shared<backend::BackendPipeline>();
        if (!new_backend->Init(FLAGS_config, false)) {
            LOG(ERROR) << "failed to initialize ba_btc_hba backend";
            return 2;
        }
    } else if (backend_mode == backend::BackendMode::kLegacy) {
        LoopClosing::Options loop_options;
        loop_options.online_mode_ = false;
        legacy_backend = std::make_shared<LoopClosing>(loop_options);
        legacy_backend->Init(FLAGS_config);
    }
    LOG(INFO) << "offline backend mode: " << backend::BackendModeName(backend_mode);
    const std::string lidar_topic = yaml.GetValue<std::string>("common", "lidar_topic");
    const std::string livox_lidar_topic = yaml.GetValue<std::string>("common", "livox_lidar_topic");
    std::string imu_topic = yaml.GetValue<std::string>("common", "imu_topic");
    if (lio.IsMultiLidarEnabled()) {
        const auto* primary = lio.GetMultiLidarConfig().PrimaryLidar();
        if (!primary) {
            LOG(ERROR) << "multi-lidar primary sensor is missing";
            return 2;
        }
        imu_topic = primary->imu_topic;
    }

    std::shared_ptr<ui::PangolinWindow> ui;
    if (with_ui) {
        ui = std::make_shared<ui::PangolinWindow>();
        if (ui->Init()) {
            lio.SetUI(ui);
        } else {
            LOG(ERROR) << "failed to init 3D UI, continue without Pangolin";
            ui.reset();
        }
    }

    // 阶段 3：准备统计并定义消费操作。
    std::ofstream tum, frame_stats_csv;
    try {
        OpenOutput(tum, FLAGS_output_tum, "output_tum");
        OpenOutput(frame_stats_csv, FLAGS_output_frame_stats_csv, "output_frame_stats_csv");
    } catch (const std::exception& e) {
        LOG(ERROR) << e.what();
        return 2;
    }
    double last_tum_timestamp = 0.0;

    if (frame_stats_csv.is_open()) {
        frame_stats_csv << "begin_time,end_time,partial,merged_points,present_lidar_ids,missing_lidar_ids";
        for (const auto& sensor : lio.GetMultiLidarConfig().lidars) {
            frame_stats_csv << ",points_lidar_" << sensor.id;
        }
        frame_stats_csv << "\n";
    }

    int consumed_frames = 0;
    int output_frames = 0;
    int complete_frames = 0;
    int partial_frames = 0;
    std::size_t dispatched_keyframes = 0;
    std::vector<TimedPose> frame_poses;
    std::map<int, std::size_t> frames_by_lidar;
    std::map<int, std::size_t> points_by_lidar;

    auto write_frame_stats = [&]() {
        if (!lio.IsMultiLidarEnabled()) return;
        const auto& stats = lio.GetCurrentFrameStats();
        if (stats.partial) {
            ++partial_frames;
        } else {
            ++complete_frames;
        }
        for (const int id : stats.present_lidar_ids) ++frames_by_lidar[id];
        for (const auto& [id, points] : stats.points_by_lidar) points_by_lidar[id] += points;
        if (!frame_stats_csv.is_open()) return;
        frame_stats_csv << std::fixed << std::setprecision(9) << stats.begin_time << ',' << stats.end_time << ','
                        << (stats.partial ? 1 : 0) << ',' << stats.merged_points << ",\""
                        << JoinIds(stats.present_lidar_ids) << "\",\"" << JoinIds(stats.missing_lidar_ids) << '"';
        for (const auto& sensor : lio.GetMultiLidarConfig().lidars) {
            const auto it = stats.points_by_lidar.find(sensor.id);
            frame_stats_csv << ',' << (it == stats.points_by_lidar.end() ? 0 : it->second);
        }
        frame_stats_csv << '\n';
    };

    // [offline-slam-drain-status]
    auto drain = [&]() {
        while (!debug::flg_exit) {
            const auto status = lio.RunDetailed();
            if (status == LaserMapping::RunStatus::kNoData) break;
            ++consumed_frames;
            write_frame_stats();
            if (status == LaserMapping::RunStatus::kOutput) {
                ++output_frames;
                const NavState state = lio.GetState();
                if (state.pose_is_ok_) {
                    WriteTumPose(tum, state.timestamp_, state.GetPose(), last_tum_timestamp);
                    frame_poses.push_back({state.timestamp_, state.GetPose()});
                }
            }
            // [offline-slam-drain-status]
            // 游标跨 drain 调用保留，仅分发尚未交给后端的关键帧。
            // [offline-slam-keyframe-cursor]
            const auto current_keyframes = lio.GetAllKeyframes();
            while (dispatched_keyframes < current_keyframes.size()) {
                const auto& keyframe = current_keyframes[dispatched_keyframes++];
                if (new_backend) new_backend->AddKeyframe(keyframe);
                if (legacy_backend) legacy_backend->AddKF(keyframe);
            }
            if (FLAGS_max_lidar_frames > 0 && consumed_frames >= FLAGS_max_lidar_frames) {
                debug::flg_exit = true;
            }
            // [offline-slam-keyframe-cursor]
        }
    };

    // 阶段 4：注册 bag 输入回调。
    InputPacer input_pacer(FLAGS_playback_rate);
    RosbagIO rosbag(FLAGS_input_bag);
    rosbag.AddImuHandle(imu_topic, [&](IMUPtr imu) {
        input_pacer.Wait(imu->timestamp);
        lio.ProcessIMU(imu);
        drain();
        return true;
    });

    const auto topic_types = ReadBagTopicTypes(FLAGS_input_bag);
    if (lio.IsMultiLidarEnabled()) {
        for (const auto& sensor : lio.GetMultiLidarConfig().lidars) {
            if (IsLivoxCustomMsg(topic_types, sensor.lidar_topic)) {
                rosbag.AddLivoxCloudHandle(sensor.lidar_topic, [&, id = sensor.id](auto cloud) {
                    lio.ProcessPointCloud2(cloud, id);
                    drain();
                    return true;
                });
            } else {
                rosbag.AddPointCloud2Handle(sensor.lidar_topic, [&, id = sensor.id](auto cloud) {
                    lio.ProcessPointCloud2(cloud, id);
                    drain();
                    return true;
                });
            }
        }
    } else {
        if (!lidar_topic.empty() && lidar_topic != livox_lidar_topic) {
            rosbag.AddPointCloud2Handle(lidar_topic, [&](auto cloud) {
                lio.ProcessPointCloud2(cloud);
                drain();
                return true;
            });
        }
        if (!livox_lidar_topic.empty()) {
            rosbag.AddLivoxCloudHandle(livox_lidar_topic, [&](auto cloud) {
                lio.ProcessPointCloud2(cloud);
                drain();
                return true;
            });
        }
    }

    // 阶段 5：回放并等待最终优化。
    // [offline-slam-final-drain]
    Timer::Evaluate([&]() { rosbag.Go(); }, "Offline SLAM Bag Playback");
    Timer::Evaluate(
        [&]() {
            lio.FlushMultiLidar();
            drain();
        },
        "Offline SLAM Final Flush");

    if (new_backend) {
        Timer::Evaluate([&]() { new_backend->WaitUntilIdle(true); }, "Offline Backend Final Optimization");
    }
    // [offline-slam-final-drain]

    // 阶段 6：检查关键帧并导出地图。
    const auto keyframes = lio.GetAllKeyframes();
    if (keyframes.empty()) {
        LOG(ERROR) << "no keyframes were generated; cannot export tiled map";
        Timer::PrintAll();
        return 4;
    }

    const std::filesystem::path map_dir(FLAGS_output_map_dir);
    if (!FLAGS_output_mapping_cache.empty()) {
        try {
            const auto cache = std::filesystem::weakly_canonical(FLAGS_output_mapping_cache);
            const auto dest = std::filesystem::weakly_canonical(map_dir);
            const auto relative = cache.lexically_relative(dest);
            const auto inverse = dest.lexically_relative(cache);
            if (relative.empty() || *relative.begin() != ".." || inverse.empty() || *inverse.begin() != ".." ||
                !SaveMappingCache(cache, lio, keyframes, frame_poses, new_backend)) {
                LOG(ERROR) << "精修缓存写入失败，请指定独立于地图且尚不存在的新目录";
                return 4;
            }
            LOG(INFO) << "精修缓存已保存，关键帧数 " << keyframes.size();
        } catch (const std::exception& e) {
            LOG(ERROR) << "无法导出精修缓存 " << e.what();
            return 4;
        }
    }
    const std::string global_map_path =
        FLAGS_output_global_map.empty() ? (map_dir / "global.pcd").string() : FLAGS_output_global_map;
    map_frame::Metadata map_metadata;
    if (!FLAGS_backend_evaluation_only) {
        bool map_saved = false;
        Timer::Evaluate(
            [&]() {
                const bool use_lio_pose =
                    backend_mode == backend::BackendMode::kDisabled;
                const auto global_map =
                    lio.GetGlobalMap(use_lio_pose, true, 0.1F, true);
                // [offline-slam-export-replace]
                if (!map_frame::EstimateStartGroundFrame(
                        global_map, keyframes.front()->GetOptPose(), map_export_options,
                        map_metadata, map_frame_error)) {
                    return;
                }
                map_frame::TransformCloudInPlace(map_metadata, global_map);
                if (std::filesystem::exists(map_dir)) {
                    std::filesystem::remove_all(map_dir);
                }
                std::filesystem::create_directories(map_dir);
                // [offline-slam-export-replace]
                TiledMap::Options tm_options;
                tm_options.map_path_ = map_dir.string();
                TiledMap tiled_map(tm_options);
                const SE3 start_pose = map_frame::TransformPose(
                    map_metadata, keyframes.front()->GetOptPose());
                if (!tiled_map.ConvertFromFullPCD(
                        global_map, start_pose, map_dir.string())) {
                    return;
                }
                if (lightning::pcd_io::SaveWorldCloudBinaryCompressed(global_map_path, *global_map) != 0) {
                    return;
                }
                if (map_export_options.export_pgm) {
                    const SE3 T_imu_primary(
                        Quatd(lio.GetLidarToImuRotation()).normalized(),
                        lio.GetLidarToImuTranslation());
                    std::vector<navigation_map::RaycastFrame> raycast_frames;
                    raycast_frames.reserve(keyframes.size());
                    for (const auto& keyframe : keyframes) {
                        if (!keyframe || !keyframe->GetCloud()) continue;
                        const SE3 pose = use_lio_pose ? keyframe->GetLIOPose()
                                                     : keyframe->GetOptPose();
                        raycast_frames.push_back({
                            lio.PrepareMapExportCloud(keyframe->GetCloud()),
                            map_frame::TransformPose(map_metadata, pose) *
                                T_imu_primary});
                    }
                    navigation_map::SensorOrigins sensor_origins{
                        {0, Vec3d::Zero()}};
                    if (lio.IsMultiLidarEnabled()) {
                        for (const auto& sensor :
                             lio.GetMultiLidarConfig().lidars) {
                            sensor_origins[static_cast<std::uint8_t>(sensor.id)] =
                                sensor.t_lidar_to_primary;
                        }
                    }
                    navigation_map::ExportResult pgm_result;
                    if (!navigation_map::ExportPgmAndYaml(
                            global_map, raycast_frames, sensor_origins,
                            map_dir.string(), map_export_options, pgm_result,
                            map_frame_error)) {
                        return;
                    }
                    LOG(INFO) << "exported navigation map " << pgm_result.width << "x"
                              << pgm_result.height << ", origin=["
                              << pgm_result.origin_x << ", " << pgm_result.origin_y
                              << "] occupied_cells=" << pgm_result.occupied_cells
                              << " free_cells=" << pgm_result.free_cells
                              << " unknown_cells=" << pgm_result.unknown_cells
                              << " rays=" << pgm_result.ray_count;
                }
                map_saved = true;
            },
            "Offline Tiled Map Export");
        if (!map_saved) {
            LOG(ERROR) << "failed to export map: "
                       << (map_frame_error.empty() ? global_map_path : map_frame_error);
            Timer::PrintAll();
            return 4;
        }
    }
    const map_frame::Metadata* metadata =
        map_metadata.normalized ? &map_metadata : nullptr;

    // 阶段 7：导出轨迹和后端资料。
    // [offline-slam-rewrite-trajectories]
    if (!FLAGS_output_tum.empty()) {
        if (tum.is_open()) tum.close();
        const std::filesystem::path tum_path(FLAGS_output_tum);
        const auto parent = tum_path.parent_path();
        const auto stem = tum_path.stem().string();
        if (!SaveFrameTrajectoryTum(frame_poses, FLAGS_output_tum, metadata) ||
            !SaveKeyframeTrajectoryTum(
                keyframes, (parent / (stem + "_keyframes_lio.tum")).string(),
                true, metadata) ||
            !SaveKeyframeTrajectoryTum(
                keyframes, (parent / (stem + "_keyframes_opt.tum")).string(),
                false, metadata) ||
            !SaveCorrectedFrameTrajectoryTum(
                frame_poses, keyframes, (parent / (stem + "_opt.tum")).string(),
                metadata)) {
            LOG(ERROR) << "failed to save map-consistent trajectories";
            Timer::PrintAll();
            return 4;
        }
    }
    // [offline-slam-rewrite-trajectories]

    if (new_backend) {
        const std::string diagnostics = FLAGS_output_backend_diagnostics.empty()
                                            ? (map_dir / "backend_diagnostics").string()
                                            : FLAGS_output_backend_diagnostics;
        if (!new_backend->SaveDiagnostics(diagnostics, metadata)) {
            if (metadata) {
                LOG(ERROR) << "failed to save map-consistent backend diagnostics to "
                           << diagnostics;
                Timer::PrintAll();
                return 4;
            }
            LOG(WARNING) << "failed to save backend diagnostics to " << diagnostics;
        }
        if (!FLAGS_backend_evaluation_only && new_backend->GetOptions().btc.enabled &&
            !new_backend->SaveRelocalizationDatabase(
                (map_dir / "btc_relocalization").string(), metadata)) {
            LOG(ERROR) << "failed to save required BTC relocalization database under " << map_dir;
            Timer::PrintAll();
            return 4;
        }
    }
    // [offline-slam-finalize-map]
    if (!FLAGS_backend_evaluation_only &&
        (!map_frame::SaveMetadata(map_dir.string(), map_metadata, map_frame_error) ||
         !map_manifest::SaveExportManifest(map_dir.string(), manifest_options, map_frame_error))) {
        LOG(ERROR) << "failed to finalize map package: " << map_frame_error;
        Timer::PrintAll();
        return 4;
    }
    // [offline-slam-finalize-map]

    // 阶段 8：汇总并退出。
    Timer::PrintAll();
    if (ui && FLAGS_wait_ui) {
        while (!ui->ShouldQuit()) std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }
    if (ui) ui->Quit();

    LOG(INFO) << "done, consumed fused frames=" << consumed_frames << ", output frames=" << output_frames
              << ", keyframes=" << keyframes.size() << ", tiled map=" << FLAGS_output_map_dir;
    if (lio.IsMultiLidarEnabled()) {
        LOG(INFO) << "multi-lidar SLAM synchronization: complete=" << complete_frames
                  << ", partial=" << partial_frames << ", late_drops=" << lio.GetMultiLidarLateDropCount()
                  << ", duplicate_drops=" << lio.GetMultiLidarDuplicateDropCount()
                  << ", tolerance_drops=" << lio.GetMultiLidarToleranceDropCount()
                  << ", invalid_drops=" << lio.GetMultiLidarInvalidDropCount();
        for (const auto& sensor : lio.GetMultiLidarConfig().lidars) {
            LOG(INFO) << "lidar " << sensor.id << ": present_frames=" << frames_by_lidar[sensor.id]
                      << ", input_points=" << points_by_lidar[sensor.id];
        }
    }
    return 0;
}
