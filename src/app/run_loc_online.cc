//
// Created by xiang on 25-3-18.
//

/**
 * @file run_loc_online.cc
 * @brief 在线定位程序入口，选择定位模式并管理系统的启动、运行与退出。
 * @details 由运行脚本启动；LiDAR 模式使用 lightning::LocSystem，纯组合导航模式使用
 * lightning::InsLocSystem。传感器处理和业务发布由相应系统对象完成。
 * @par 阅读入口
 * 先查看本文件 main 的主要流程和同名阶段注释；ins_only 在模式分支内运行并返回，
 * 后续阶段属于 LiDAR 分支。算法细节沿下列系统函数继续阅读。
 * @see lightning::LocSystem::Init(), lightning::LocSystem::SetInitPose(),
 *      lightning::LocSystem::Spin(), lightning::LocSystem::Finish(),
 *      @ref online_localization_flow "在线定位数据流"
 */

#include <gflags/gflags.h>
#include <glog/logging.h>
#include <yaml-cpp/yaml.h>

#include <cmath>
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <memory>
#include <filesystem>
#include <stdexcept>
#include <thread>
#include <vector>

#include "app/online_bag_player.h"
#include "core/system/loc_system.h"
#include "core/system/ins_loc_system.h"
#include "ui/pangolin_window.h"
#include "wrapper/ros_utils.h"
#include "utils/online_logging.h"
#include "utils/thread_scheduling.h"
#include "core/localization/lidar_loc/lidar_loc.h"
#include "utils/causal_trace.h"

DEFINE_string(config, "./config/default.yaml", "配置文件");
DEFINE_bool(map_fault_only, false, "地图预检失败时只发送故障心跳，等待人工退出");
DEFINE_string(map, "", "地图目录；非空时覆盖配置中的 system.map_path");

/// 运行定位的测试
DEFINE_bool(use_config_initial_pose, true,
            "use online_localization.initial_pose, falling back to offline_localization.initial_pose");
DEFINE_string(bag, "", "optional ROS 2 bag for in-process online regression playback");
DEFINE_double(playback_rate, 1.0, "sensor-time playback rate used with --bag");
DEFINE_int32(post_wait_seconds, 15, "drain time after embedded bag playback");
DEFINE_string(output_tum, "", "optional PGO global-correction TUM trajectory");
DEFINE_string(output_high_frequency_tum, "", "optional live high-frequency TUM trajectory");
DEFINE_string(output_published_tum, "", "optional live published rear-axle TUM trajectory");
DEFINE_string(incident_dir, "", "bounded incident archive; defaults beside output_tum when enabled in YAML");
DEFINE_string(match_failure_dir, "", "protected matching evidence archive; independent of rolling incident bags");

namespace {

bool ReadInitialPose(const std::string& config_path, lightning::SE3& pose) {
    const YAML::Node root = YAML::LoadFile(config_path);
    YAML::Node node;
    if (root["online_localization"] && root["online_localization"]["initial_pose"]) {
        node = root["online_localization"]["initial_pose"];
    } else if (root["offline_localization"] && root["offline_localization"]["initial_pose"]) {
        node = root["offline_localization"]["initial_pose"];
    } else {
        return false;
    }
    if (node["enabled"] && !node["enabled"].as<bool>()) return false;

    const auto translation = node["translation"].as<std::vector<double>>();
    const auto quaternion_xyzw = node["quaternion_xyzw"].as<std::vector<double>>();
    if (translation.size() != 3 || quaternion_xyzw.size() != 4) {
        throw std::runtime_error("initial pose must contain a 3D translation and XYZW quaternion");
    }
    for (const double value : translation) {
        if (!std::isfinite(value)) throw std::runtime_error("initial pose translation contains a non-finite value");
    }
    for (const double value : quaternion_xyzw) {
        if (!std::isfinite(value)) throw std::runtime_error("initial pose quaternion contains a non-finite value");
    }

    lightning::Quatd q(quaternion_xyzw[3], quaternion_xyzw[0], quaternion_xyzw[1], quaternion_xyzw[2]);
    if (q.norm() < 1e-9) throw std::runtime_error("initial pose quaternion has zero norm");
    q.normalize();
    pose = lightning::SE3(q, lightning::Vec3d(translation[0], translation[1], translation[2]));
    return true;
}

}  // namespace

/**
 * @brief 按配置启动在线定位系统，并在 ROS 关闭后完成运行收尾。
 * @details LiDAR 分支沿 LocSystem::Init()、LocSystem::SetInitPose()、LocSystem::Spin()
 * 执行；退出时调用 LocSystem::Finish() 并按 flags 保存轨迹。
 * @return 正常结束返回 0；模式、初始化、回放或输出设置失败返回非零值。
 * @see lightning::LocSystem, lightning::InsLocSystem
 *
 * @par 主要流程
 * 1. <b>准备进程与 ROS</b>：初始化日志、解析 flags、应用线程调度策略并启动 ROS。
 * 2. <b>选择定位模式</b>：ins_only 分支独立初始化、运行和退出；LiDAR 模式进入后续阶段。
 * 3. <b>初始化 LiDAR 系统</b>：创建 LocSystem，并按需开启实际发布轨迹记录。
 * 4. <b>提供初始位姿</b>：读取配置中的初始位姿，缺省使用单位位姿，再开启定位输入。
 * 5. <b>启动回放与事件循环</b>：按需启动进程内 bag 回放线程，随后进入 LocSystem::Spin。
 * 6. <b>等待线程并结束运行</b>：Spin 返回后等待回放线程、Finish 算法、按需导出轨迹并关闭 ROS。
 * @note bag 回放后的 post_wait_seconds 是固定等待时间，不能证明全部队列已排空；结尾轨迹导出的返回值未检查，返回 0 不能证明这些文件保存成功。
 */
int main(int argc, char** argv) {
    // 阶段 1：准备进程与 ROS。
    google::InitGoogleLogging(argv[0]);
    FLAGS_colorlogtostderr = true;
    FLAGS_stderrthreshold = google::INFO;

    if (argc == 4 && std::string_view(argv[1]) == "--relocalization-worker") {
        FLAGS_logtostderr = true;
        return lightning::loc::LidarLoc::RunRelocalizationWorker(argv[2], argv[3]);
    }
    google::ParseCommandLineFlags(&argc, &argv, true);
    using namespace lightning;

    std::string scheduling_error;
    if (!FLAGS_map_fault_only && !threading::InitializeOnlineThreadPolicy(&scheduling_error)) {
        LOG(ERROR) << "event=LOC_SCHEDULING_FAILED 定位线程调度配置失败 detail=" << scheduling_error;
        return 2;
    }
    OnlineLogging online_logging;
    if (threading::DualCoreTracking()) {
        LOG(INFO) << "event=LOC_DUAL_CORE 双核定位已启用 cpuset=10-11 sensor=10 match=11 "
                     "executor=11 output=11 lio_threads=1 ndt_threads=" << threading::DualCoreNdtThreads()
                  << " lio_match_threads=" << threading::DualCoreLioMatchThreads()
                  << " lio_match_worker=" << (threading::DualCoreLioMatchThreads() == 2 ? "11" : "off")
                  << " ndt_worker=" << (threading::DualCoreNdtThreads() == 2 ? "10" : "off")
                  << " relocalization=0-9";
    }
    // Start the optional trace writer while the main thread still has the
    // background mask; lazy initialization from a critical callback would
    // otherwise inherit the critical mask.
    (void)profiling::CausalTraceEnabled();
    rclcpp::init(argc, argv);

    // 阶段 2：选择定位模式。
    try {
        const auto config = YAML::LoadFile(FLAGS_config);
        const std::string mode = config["system"] && config["system"]["localization_mode"]
            ? config["system"]["localization_mode"].as<std::string>() : "lidar";
        if (mode == "ins_only") {
            if (!FLAGS_map.empty() || !FLAGS_bag.empty() || !FLAGS_output_tum.empty() || !FLAGS_output_high_frequency_tum.empty()) {
                LOG(ERROR) << "event=INS_REPLAY_USAGE ins_only 模式请使用 scripts/replay_ins_only.sh 按时钟回放输入数据；"
                           << "支持 --output_published_tum，不能使用 map/PGO/LIO 参数";
                rclcpp::shutdown();
                return 2;
            }
            InsLocSystem ins;
            if (!ins.Init(FLAGS_config, FLAGS_output_published_tum)) { rclcpp::shutdown(); return 1; }
            ins.Spin();
            rclcpp::shutdown();
            return 0;
        }
        if (mode != "lidar") throw std::invalid_argument("system.localization_mode must be lidar or ins_only");
    } catch (const std::exception& error) {
        LOG(ERROR) << "event=LOC_INITIALIZATION_EXCEPTION 定位初始化异常 detail=" << error.what(); rclcpp::shutdown(); return 2;
    }

    // 阶段 3：初始化 LiDAR 系统。
    // [online-loc-create-system]
    // Resolve the optional archive before constructing the matching worker. No
    // image generation or additional sensor subscription runs in this process.
    std::string match_failure_dir = FLAGS_match_failure_dir;
    const std::string trajectory_anchor = !FLAGS_output_published_tum.empty() ? FLAGS_output_published_tum : FLAGS_output_tum;
    if (match_failure_dir.empty() && !std::getenv("SANY_MATCH_FAILURE_DIR") && !trajectory_anchor.empty()) {
        match_failure_dir = (std::filesystem::absolute(trajectory_anchor).parent_path() / "match_failures").string();
    }
    if (!match_failure_dir.empty()) {
        match_failure_dir = std::filesystem::absolute(match_failure_dir).string();
        if (setenv("SANY_MATCH_FAILURE_DIR", match_failure_dir.c_str(), 1) != 0) {
            LOG(ERROR) << "event=LOC_EVIDENCE_DIR_FAILED 无法配置匹配证据目录";
            return 2;
        }
    }
    LocSystem::Options opt;
    opt.map_fault_only = FLAGS_map_fault_only;
    opt.record_global_trajectory = !FLAGS_output_tum.empty();
    opt.record_internal_high_frequency_trajectory = !FLAGS_output_high_frequency_tum.empty();
    if (!FLAGS_incident_dir.empty()) opt.incident_directory = std::filesystem::absolute(FLAGS_incident_dir).string();
    else if (!trajectory_anchor.empty()) opt.incident_directory =
        (std::filesystem::absolute(trajectory_anchor).parent_path() / "incidents").string();
    LocSystem loc(opt);

    if (!loc.Init(FLAGS_config, FLAGS_map)) {
        if (!rclcpp::ok()) return 0;  // 地图故障待机期间人工退出。
        LOG(ERROR) << "event=LOC_INIT_FAILED 定位初始化失败";
        return -1;
    }
    // [online-loc-create-system]
    if (!FLAGS_output_published_tum.empty() &&
        !loc.StartPublishedTrajectoryTum(FLAGS_output_published_tum)) {
        LOG(ERROR) << "event=LOC_TUM_START_FAILED 后轴发布轨迹 TUM 记录器启动失败";
        return -1;
    }

    // 阶段 4：提供初始位姿。
    // [online-loc-initial-pose]
    /// 先提供初始位姿并打开输入处理，再进入 ROS 事件循环。
    SE3 initial_pose;
    try {
        if (FLAGS_use_config_initial_pose && ReadInitialPose(FLAGS_config, initial_pose)) {
            LOG(INFO) << "event=LOC_INITIAL_POSE 在线定位初始位姿 pose=" << initial_pose.translation().transpose();
        } else {
            LOG(WARNING) << "event=LOC_INITIAL_POSE_UNSET 未配置在线定位初始位姿，使用单位变换";
        }
    } catch (const std::exception& e) {
        LOG(ERROR) << "event=LOC_INITIAL_POSE_INVALID 在线定位初始位姿无效 detail=" << e.what();
        return -1;
    }
    loc.SetInitPose(initial_pose);
    // [online-loc-initial-pose]

    // 阶段 5：启动回放与事件循环。
    std::shared_ptr<OnlineBagPlayer> bag_player;
    std::thread bag_thread;
    std::exception_ptr bag_error;
    if (!FLAGS_bag.empty()) {
        bag_player = std::make_shared<OnlineBagPlayer>();
        if (!bag_player->Init(FLAGS_config, FLAGS_bag, FLAGS_playback_rate)) {
            LOG(ERROR) << "event=LOC_BAG_PLAYER_INIT_FAILED 内嵌在线数据回放器初始化失败";
            return -1;
        }
        bag_thread = std::thread([bag_player, &bag_error]() {
            try {
                bag_player->Run();
                if (rclcpp::ok()) rclcpp::sleep_for(std::chrono::seconds(std::max(0, FLAGS_post_wait_seconds)));
            } catch (...) {
                bag_error = std::current_exception();
            }
            rclcpp::shutdown();
        });
    }
    // [online-loc-spin-finish]
    std::exception_ptr spin_error;
    try {
        loc.Spin();
    } catch (...) {
        spin_error = std::current_exception();
        rclcpp::shutdown();
    }
    // 阶段 6：等待线程并结束运行。
    if (bag_thread.joinable()) bag_thread.join();
    loc.Finish();
    if (spin_error || bag_error) {
        try {
            std::rethrow_exception(spin_error ? spin_error : bag_error);
        } catch (const std::exception& e) {
            LOG(ERROR) << "event=LOC_EXECUTION_FAILED 在线定位事件循环或回放异常 detail=" << e.what();
        } catch (...) {
            LOG(ERROR) << "event=LOC_EXECUTION_FAILED 在线定位事件循环或回放发生未知异常";
        }
        return 1;
    }
    // [online-loc-spin-finish]
    // 这里未检查轨迹导出的返回值，正常退出不能作为轨迹保存成功的判据。
    if (!FLAGS_output_tum.empty()) loc.SaveTrajectoryTum(FLAGS_output_tum);
    if (!FLAGS_output_high_frequency_tum.empty()) {
        loc.SaveHighFrequencyTrajectoryTum(FLAGS_output_high_frequency_tum);
    }

    rclcpp::shutdown();

    return 0;
}
