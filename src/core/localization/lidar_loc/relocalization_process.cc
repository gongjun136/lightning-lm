#include "core/localization/lidar_loc/lidar_loc.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <glog/logging.h>
#include <sys/prctl.h>
#include <sys/socket.h>
#include <unistd.h>

#include "io/yaml_io.h"
#include "utils/relocalization_channel.h"
#include "utils/thread_scheduling.h"

namespace lightning::loc {
namespace {
using Clock = RelocalizationChannel::Clock;
using namespace std::chrono_literals;
using Pose = std::array<double, 7>;
constexpr std::size_t kMaxPoints = 500000;
constexpr std::uint64_t kProtocol = 0x4c4f435f49504303ULL;

// 只在本机同一构建的父子进程之间传输固定大小、无指针的数据。
struct Request {
    std::uint64_t protocol = kProtocol, sequence = 0, generation = 0, stamp = 0, count = 0;
    double timestamp = 0;
    Pose odometry{};
    ReachabilityEvidence motion{};
    RecoveryEvidence recovery{};
    bool ever_localized = false;
};
struct Response {
    std::uint64_t protocol = kProtocol, sequence = 0, generation = 0;
    double timestamp = 0, score = 0, interval = 0;
    Pose pose{};
    LidarLoc::MatchMetrics metrics;
    std::array<char, 128> reason{};
    bool selected = false, has_evidence = false;
    diagnostics::MatchFailureRecorder::Frame evidence;
};
static_assert(std::is_trivially_copyable_v<Request> && std::is_trivially_copyable_v<Response> &&
              std::is_trivially_copyable_v<PointType>);

Pose Encode(const SE3& pose) {
    const auto& t = pose.translation();
    const auto& q = pose.unit_quaternion();
    return {t.x(), t.y(), t.z(), q.x(), q.y(), q.z(), q.w()};
}

bool Decode(const Pose& data, SE3& pose) {
    if (!std::all_of(data.begin(), data.end(), [](double v) { return std::isfinite(v); })) return false;
    Quatd q(data[6], data[3], data[4], data[5]);
    if (std::abs(q.norm() - 1) > 1e-6) return false;
    pose = SE3(q.normalized(), Vec3d(data[0], data[1], data[2]));
    return true;
}
}  // namespace

bool LidarLoc::RunIsolatedAttempt(const CloudPtr& input, std::uint64_t generation) {
    auto reject = [&](const char* reason) {
        relocalization_channel_.reset();
        retry_after_ = Clock::now() + 1s;
        last_match_stats_ = {};
        last_match_stats_.relocalization_reason = reason;
        LOG(ERROR) << "event=LOC_RELOCALIZATION_WORKER_FAILED 独立重定位未提交 reason=" << reason;
        return false;
    };
    if (Clock::now() < retry_after_) return false;
    if (!input || input->empty() || input->size() > kMaxPoints || !current_lo_pose_.matrix().allFinite())
        return reject("invalid_request");
    if (!relocalization_channel_) {
        std::error_code error;
        const auto executable = std::filesystem::read_symlink("/proc/self/exe", error);
        relocalization_channel_ = std::make_unique<RelocalizationChannel>();
        // 兄弟 scope 由用户管理器创建。不能在跟踪 scope 内用 taskset 扩大 cpuset。
        if (error || !relocalization_channel_->Start({
                "/usr/bin/systemd-run", "--user", "--scope", "--quiet", "--no-ask-password",
                "--property=AllowedCPUs=0-9", "/usr/bin/taskset", "-c", "0-9", executable.string(),
                "--relocalization-worker", worker_config_, options_.map_option_.map_path_}))
            return reject("spawn_failed");
        worker_generation_ = generation;
        worker_started_ = Clock::now();
        worker_ready_ = false;
        LOG(INFO) << "event=LOC_RELOCALIZATION_WORKER_START 正在启动独立重定位进程 pid="
                  << relocalization_channel_->Pid();
    }

    auto& channel = *relocalization_channel_;
    if (!worker_ready_) {
        // 加载数据库期间继续消费新扫描，不排队重放启动前的旧扫描。
        if (Clock::now() - worker_started_ > 30s) return reject("startup_timeout");
        if (!channel.HasInput()) return false;
        std::uint64_t hello = 0;
        if (!channel.Receive(&hello, sizeof(hello), Clock::now() + 100ms) || hello != kProtocol)
            return reject("startup_failed");
        worker_ready_ = true;
    }

    Request request;
    request.sequence = ++request_sequence_;
    request.generation = generation;
    request.timestamp = current_timestamp_;
    request.stamp = input->header.stamp;
    request.count = input->size();
    request.odometry = Encode(current_lo_pose_);
    request.ever_localized = evidence_ever_localized_;
    request.motion = motion_evidence_;
    request.recovery = recovery_evidence_;
    Response result;
    const auto deadline = Clock::now() + std::chrono::duration<double>(
        std::min(8.0, options_.relocalization_confirmation_max_interval_));
    const auto limit = std::chrono::time_point_cast<Clock::duration>(deadline);
    if (!channel.Send(&request, sizeof(request), limit) ||
        !channel.Send(input->points.data(), request.count * sizeof(PointType), limit) ||
        !channel.Receive(&result, sizeof(result), limit)) return reject("channel_timeout_or_exit");
    const auto fresh = [&] {
        return generation == lio_health_generation_.load() && lio_confirmation_healthy_.load() &&
               !confirmation_reset_requested_.load() && Clock::now() <= limit;
    };
    if (result.protocol != kProtocol || result.sequence != request.sequence ||
        result.generation != generation || result.timestamp != current_timestamp_ || !fresh())
        return reject("stale_result");

    MatchStats summary;
    static_cast<MatchMetrics&>(summary) = result.metrics;
    summary.relocalization_reason.assign(result.reason.begin(),
        std::find(result.reason.begin(), result.reason.end(), '\0'));
    if (!result.selected) {
        last_match_stats_ = summary;
        if (result.has_evidence) RecordFailureEvidence(input, result.evidence);
        return false;
    }
    relocalization_channel_.reset();
    SE3 pose;
    if (!Decode(result.pose, pose) || !std::isfinite(result.score) || !std::isfinite(result.interval) ||
        !summary.relocalization_attempted || !summary.relocalization_candidate_found ||
        summary.relocalization_confirmation_count < options_.relocalization_confirmation_count_ ||
        (options_.enable_relocalization_map_consistency_ &&
            (!summary.map_consistency_evaluated || !summary.map_consistency_passed)))
        return reject("invalid_result");
    if (recovery_evidence_.Compare(current_timestamp_, generation, pose).conflict())
        return reject("lio_motion_conflict");
    map_->LoadOnPose(pose);
    if (!UpdateGlobalMap()) return reject("selected_target_unavailable");
    if (!fresh()) return reject("stale_result");
    return CommitRelocalization(pose, result.score, summary, result.interval);
}

bool LidarLoc::ServeRelocalization(RelocalizationChannel& channel) {
    if (!channel.Send(&kProtocol, sizeof(kProtocol), Clock::now() + 1s)) return false;
    std::uint64_t previous = 0;
    for (;;) {
        Request request;
        if (!channel.Receive(&request, sizeof(request), Clock::now() + 30s)) return true;
        if (request.protocol != kProtocol || request.sequence <= previous ||
            !request.count || request.count > kMaxPoints || !std::isfinite(request.timestamp) ||
            (previous && request.generation != lio_health_generation_.load()) ||
            !Decode(request.odometry, current_lo_pose_)) return false;
        previous = request.sequence;
        CloudPtr scan(new PointCloudType);
        scan->resize(request.count);
        scan->header.stamp = request.stamp;
        if (!channel.Receive(scan->points.data(), request.count * sizeof(PointType), Clock::now() + 2s))
            return false;
        current_lo_pose_set_ = true;
        current_timestamp_ = request.timestamp;
        lio_health_generation_.store(request.generation);
        recovery_evidence_ = request.recovery;
        evidence_ever_localized_ = request.ever_localized;
        motion_evidence_ = request.ever_localized && request.motion.stamp == request.timestamp
                               ? request.motion : ReachabilityEvidence{};
        last_match_stats_ = {};
        worker_has_evidence_ = false;
        Response result;
        result.sequence = request.sequence;
        result.timestamp = current_timestamp_;
        result.generation = request.generation;
        result.selected = TryGlobalRelocalization(scan);
        result.metrics = last_match_stats_;
        const auto& reason = last_match_stats_.relocalization_reason;
        std::copy_n(reason.data(), std::min(reason.size(), result.reason.size() - 1), result.reason.data());
        if (worker_has_evidence_) {
            result.has_evidence = true;
            result.evidence = worker_evidence_;
        }
        if (result.selected) {
            result.pose = Encode(current_abs_pose_);
            result.score = current_score_;
            result.interval = worker_interval_;
        }
        if (!channel.Send(&result, sizeof(result), Clock::now() + 1s)) return false;
        if (result.selected) return true;
    }
}

int LidarLoc::RunRelocalizationWorker(const std::string& config, const std::string& map) {
    int type = 0;
    socklen_t length = sizeof(type);
    std::string error;
    if (getsockopt(STDIN_FILENO, SOL_SOCKET, SO_TYPE, &type, &length) || type != SOCK_STREAM ||
        prctl(PR_SET_PDEATHSIG, SIGTERM) || getppid() == 1 ||
        !threading::CheckEffectiveCpuset("0-9", &error) ||
        !threading::ConfigureCurrentThread("loc_reloc", 5, {0,1,2,3,4,5,6,7,8,9}, &error)) {
        LOG(ERROR) << "event=LOC_RELOCALIZATION_WORKER_FAILED 独立重定位进程环境无效 detail=" << error;
        return 2;
    }
    setenv("LIGHTNING_LM_COMPUTE_PROFILE", "0", 1);
    // The separate 0-9 process does not use the tracking team's worker.
    setenv("LIGHTNING_LM_NDT_THREADS", "1", 1);
    setenv("LIGHTNING_LM_CAUSAL_TRACE", "0", 1);
    setenv("LIGHTNING_LM_SOLID_CPU_AFFINITY", "0-9", 1);
    unsetenv("LIGHTNING_LM_COMPUTE_PROFILE_PATH");
    unsetenv("LIGHTNING_LM_CAUSAL_TRACE_PATH");
    unsetenv("SANY_MATCH_FAILURE_DIR");
    RelocalizationChannel channel(STDIN_FILENO);
    YAML_IO yaml(config);
    Options options;
    options.map_option_.map_path_ = map;
    options.force_2d_ = yaml.GetValue<bool>("lidar_loc", "force_2d");
    options.update_dynamic_cloud_ = false;
    LidarLoc worker(options);
    worker.worker_mode_ = true;
    if (!worker.Init(config)) return 3;
    LOG(INFO) << "event=LOC_RELOCALIZATION_WORKER_READY 独立重定位已就绪 cpus=0-9 pid=" << getpid();
    return worker.ServeRelocalization(channel) ? 0 : 4;
}
}  // namespace lightning::loc
