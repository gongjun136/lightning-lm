#include "core/localization/lidar_loc/lidar_loc.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <pcl/io/pcd_io.h>
#include <unistd.h>
#include <sys/wait.h>
#include "utils/relocalization_channel.h"

static void Require(bool condition, const char* message) { if (!condition) throw std::runtime_error(message); }

namespace lightning::loc {
class ConfirmationRetrieval final : public GlobalRelocalizer {
 public:
    int calls = 0;
    bool throttled = false;
    std::string health_probe;
    std::vector<double> offsets{0.0};
    bool Init(const std::string&, const std::string&, const SE3&) override { return true; }
    void ResetQuery() override {}
    bool IsReady() const override { return true; }
    std::size_t DatabaseSize() const override { return 4; }
    const char* Name() const override { return "confirmation_fixture"; }
    std::optional<RelocalizationResult> AddFrame(const CloudPtr&, const SE3&, double stamp) override {
        ++calls;
        if (!health_probe.empty()) {
            std::ofstream(health_probe + ".retrieving") << calls;
            for (int i = 0; i < 2000 && !std::filesystem::exists(health_probe + ".continue"); ++i)
                usleep(1000);
        }
        if (throttled) return std::nullopt;
        RelocalizationResult out;
        out.attempted = out.accepted = out.candidate_found = !offsets.empty();
        out.timestamp = stamp;
        for (double offset : offsets) {
            RelocalizationCandidate c;
            c.candidate_id = static_cast<int>(offset); c.score = .9;
            c.T_world_imu = SE3(SO3(), Vec3d(offset, 0, 0));
            out.candidates.push_back(c);
        }
        return out;
    }
};

struct LidarLocRegressionAccess {
    static ConfirmationRetrieval* Prepare(LidarLoc& loc, const CloudPtr& map, const std::string& path) {
        loc.options_.map_option_.map_path_ = path;
        loc.options_.map_option_.load_dyn_cloud_ = false;
        loc.options_.map_option_.save_dyn_when_quit_ = false;
        loc.options_.map_option_.save_dyn_when_unload_ = false;
        loc.options_.relocalization_refinement_backend_ = "plane_icp";
        loc.options_.relocalization_min_overlap_ratio_ = .75;
        loc.options_.relocalization_precheck_min_overlap_ratio_ = .55;
        loc.options_.relocalization_confirmation_max_interval_ = 8;
        loc.options_.relocalization_refinement_time_budget_ms_ = 10000;
        loc.options_.relocalization_plane_icp_options_.min_matches = 50;
        loc.options_.relocalization_plane_icp_options_.source_voxel_size = .2;
        loc.options_.relocalization_plane_icp_options_.target_voxel_size = .2;
        loc.options_.relocalization_plane_icp_options_.coarse_max_iterations = 25;
        loc.options_.relocalization_plane_icp_options_.fine_max_iterations = 20;
        loc.current_lo_pose_set_ = true; loc.current_lo_pose_ = SE3();
        loc.map_ = std::make_shared<TiledMap>(loc.options_.map_option_);
        if (!loc.map_->LoadMapIndex() || !loc.BuildRelocalizationMapCache()) throw std::runtime_error("准备合成地图失败");
        auto backend = std::make_unique<ConfirmationRetrieval>(); auto* ptr = backend.get();
        loc.global_relocalizer_ = std::move(backend);
        return ptr;
    }
    static bool Attempt(LidarLoc& loc, const CloudPtr& cloud, double stamp) {
        loc.current_timestamp_ = stamp;
        return loc.TryGlobalRelocalization(cloud);
    }
    static void CheckWorkerTarget(LidarLoc& loc) {
        loc.worker_mode_ = true;
        const SE3 origin, far(SO3(), Vec3d(10000., 0., 0.));
        Require(loc.PrepareRelocalizationTarget(origin), "initial worker map");
        const auto first = loc.relocalization_plane_registration_;
        Require(first && loc.PrepareRelocalizationTarget(origin) &&
                loc.relocalization_plane_registration_ == first, "same grid reuses immutable target");
        Require(!loc.PrepareRelocalizationTarget(far) && !loc.relocalization_plane_registration_,
                "empty target must invalidate old grid");
        Require(!loc.PrepareRelocalizationTarget(far), "empty grid cannot be cached as success");
        Require(loc.PrepareRelocalizationTarget(origin) && loc.relocalization_plane_registration_ != first,
                "return to previous grid rebuilds target");
        loc.worker_mode_ = false;
        const auto worker_target = loc.relocalization_plane_registration_;
        Require(loc.PrepareRelocalizationTarget(origin) && loc.relocalization_plane_registration_ != worker_target,
                "parent always refreshes tracking targets");
    }
    static void MotionRuntime(LidarLoc& loc) {
        loc.options_.motion_validation_ = true;
        loc.evidence_ever_localized_ = true;
    }
    static void RecoveryFrame(LidarLoc& loc, double stamp, double predicted_x) {
        loc.evidence_ever_localized_ = true;
        loc.recovery_evidence_ = {stamp, 370., 1500., predicted_x, 0., {1., 0., 0., 0.},
                                  loc.lio_health_generation_.load(), true};
    }
    static int WorkerVotes(const LidarLoc& loc) {
        // The pending window belongs to the worker. Read its response, not the parent's pending state.
        return loc.last_match_stats_.relocalization_confirmation_count;
    }
    static ReachabilityEvidence MotionFrame(LidarLoc& loc, double stamp) {
        loc.motion_evidence_ = loc.motion_history_.Snapshot(stamp, loc.evidence_ever_localized_);
        // Deliberately nonzero lever arm for this synthetic vehicle. At x=0 the
        // LiDAR alone is reachable, but its corresponding rear axle at x=-3 is not.
        loc.motion_evidence_.lidar_to_rear = {-3., 0., 0.};
        return loc.motion_evidence_;
    }
    static int Serve(const std::string& path, bool probe, bool motion, bool compete) {
        LidarLoc worker;
        worker.worker_mode_ = true;
        worker.options_.relocalization_validation_workers_ = 2;
        auto* backend = Prepare(worker, {}, path);
        if (worker.relocalization_kdtrees_.size() != 2 ||
            worker.relocalization_kdtrees_[0].get() == worker.relocalization_kdtrees_[1].get()) return 2;
        if (probe) backend->health_probe = path + "/probe";
        // ever_localized is delivered by the real Request below, never forced in this child.
        worker.options_.motion_validation_ = motion;
        worker.options_.relocalization_reject_ambiguous_ = compete;
        RelocalizationChannel channel(STDIN_FILENO);
        return worker.ServeRelocalization(channel) ? 0 : 1;
    }
    static pid_t Start(LidarLoc& loc, const std::string& path, bool probe = false,
                       bool motion = false, bool compete = true) {
        loc.global_relocalizer_.reset();
        loc.remote_ready_ = true;
        loc.worker_ready_ = false;
        loc.worker_generation_ = loc.lio_health_generation_.load();
        loc.worker_started_ = std::chrono::steady_clock::now();
        loc.relocalization_channel_ = std::make_unique<RelocalizationChannel>();
        auto& channel = *loc.relocalization_channel_;
        const char* mode = motion ? (compete ? "motion" : "motion_single") : (probe ? "probe" : "normal");
        if (!channel.Start({"/proc/self/exe", "--test-worker", path, mode})) throw std::runtime_error("无法启动重定位测试");
        while (!channel.HasInput() && std::chrono::steady_clock::now() - loc.worker_started_ < std::chrono::seconds(15))
            usleep(1000);
        if (!channel.HasInput()) throw std::runtime_error("子进程未完成准备");
        return channel.Pid();
    }
    static bool Released(const LidarLoc& loc) { return !loc.relocalization_channel_; }
    static int Count(const LidarLoc& loc) { return loc.pending_relocalization_.confirmation_count; }
    static double Created(const LidarLoc& loc) { return loc.pending_relocalization_.created_timestamp; }
    static std::string Reason(const LidarLoc& loc) { return loc.last_match_stats_.relocalization_reason; }
    static void Budget(LidarLoc& loc, double ms) { loc.options_.relocalization_refinement_time_budget_ms_ = ms; }
    static void Ambiguity(LidarLoc& loc, bool reject) { loc.options_.relocalization_reject_ambiguous_ = reject; }
    static void Limit(LidarLoc& loc, int limit) { loc.options_.relocalization_max_refinement_candidates_ = limit; }
    static void Health(LidarLoc& loc, double stamp, bool healthy) {
        NavState state; state.timestamp_ = stamp; state.pose_is_ok_ = true; state.lidar_odom_reliable_ = healthy;
        loc.ProcessLO(state);
    }
};
}



int main(int argc, char** argv) {
    using namespace lightning;
    using A = loc::LidarLocRegressionAccess;
    if (argc == 4 && std::string(argv[1]) == "--test-worker")
        return A::Serve(argv[2], std::string(argv[3]) == "probe",
                        std::string(argv[3]) == "motion" || std::string(argv[3]) == "motion_single",
                        std::string(argv[3]) != "motion_single");
    const auto folder = std::filesystem::temp_directory_path() / ("relocal_confirmation_" + std::to_string(getpid()));
    try {
        Require(!std::filesystem::exists(folder), "合成目录不能覆盖旧结果");
        std::filesystem::create_directories(folder);
        CloudPtr scan(new PointCloudType), map(new PointCloudType);
        for (int i=1;i<=36;++i) for(int j=1;j<=36;++j) for(int plane=0;plane<3;++plane) {
            PointType p{}; Vec3f v(0, i*.15f, j*.15f);
            if (plane==1) v=Vec3f(i*.15f,0,j*.15f);
            if (plane==2) v=Vec3f(i*.15f,j*.15f,0);
            p.x=v.x();p.y=v.y();p.z=v.z();scan->push_back(p);
        }
        for(double offset:{0.,20.,40.,60.}) for(auto p:*scan) {p.x+=offset;map->push_back(p);}
        pcl::io::savePCDFileBinary((folder/"0.pcd").string(),*map);
        pcl::io::savePCDFileBinary((folder/"global.pcd").string(),*map);
        {std::ofstream f(folder/"index.txt");f<<"0 0 0\n0 0 0 "<<(folder/"0.pcd").string()<<"\n# functional points\n";}
        const auto prepare=[&](loc::LidarLoc& x){return A::Prepare(x,map,folder.string());};
        { loc::LidarLoc x; prepare(x); A::CheckWorkerTarget(x); }
        // 与同一处完美几何匹配的连续候选，也不能跨越一帧独立里程计反证拼票。
        for (bool isolated : {false, true}) {
            loc::LidarLoc x;
            prepare(x);
            if (isolated) A::Start(x, folder.string());
            A::RecoveryFrame(x, 420., 2.);
            Require(!A::Attempt(x, scan, 420.) && A::WorkerVotes(x) == 1, "正确候选先得一票");
            for (double t : {420.1, 420.2}) {
                A::RecoveryFrame(x, t, 238.);
                Require(!A::Attempt(x, scan, t) && A::Reason(x) == "lio_motion_conflict" &&
                        A::WorkerVotes(x) == 0, "连续错误候选应清空已有支持");
            }
            A::RecoveryFrame(x, 420.3, 2.);
            Require(!A::Attempt(x, scan, 420.3) && A::WorkerVotes(x) == 1, "恢复后必须重新收集支持");
            A::RecoveryFrame(x, 420.4, 2.);
            Require(A::Attempt(x, scan, 420.4) && A::Released(x), "独立两次正确支持后恢复");
        }
        // End-to-end parent/worker request. Reuse the same child and the same
        // three-plane map throughout. Only the wheel evidence changes.
        for (bool compete : {true, false}) {
            loc::LidarLoc x;
            prepare(x);
            A::MotionRuntime(x);
            auto& motion = x.MotionHistory();
            for (int i=0; i<=50; ++i) {
                const double t = 30. + .02*i;
                motion.ObserveWheel(t, 1., 20.);
                if (i%5==0) motion.ObserveTracking(t, t-30., 0., true);
            }
            const auto child = A::Start(x, folder.string(), false, true, compete);
            // Missing right bracket. A real scan must pass ICP and the map gate once.
            Require(A::MotionFrame(x, 31.4).stamp == 0., "unbracketed query must use P0");
            Require(!A::Attempt(x, scan, 31.4) && A::Reason(x) == "awaiting_consistent_window" &&
                    A::WorkerVotes(x) == 1, "worker failed to generate a genuine first vote");

            for (int i=51; i<=76; ++i) motion.ObserveWheel(30. + .02*i, 1., 20.);
            const auto e = A::MotionFrame(x, 31.5);
            Require(e.stamp == 31.5 && !loc::MotionReachability::Veto(e, 31.5, 0., 0.) &&
                    loc::MotionReachability::Veto(e, 31.5, -3., 0.), "fixture must require the rear axle transform");
            Require(!A::Attempt(x, scan, 31.5) && A::Reason(x) == "motion_conflict" && !A::Released(x),
                    "a physically unreachable worker result must veto the previous vote");

            // A genuine gap invalidates the constraint. The previous vote must
            // still be gone, even when ambiguous candidate rejection is disabled.
            motion.ObserveWheel(31.70, 1., 20.);
            Require(A::MotionFrame(x, 31.70).stamp == 0., "wheel gap must remove evidence");
            Require(!A::Attempt(x, scan, 31.70) && A::Reason(x) == "awaiting_consistent_window" &&
                    A::WorkerVotes(x) == 1, "P0 cannot inherit the vote from before the motion conflict");
            motion.ObserveWheel(31.72, 1., 20.);
            Require(A::MotionFrame(x, 31.8).stamp == 0., "no new trusted anchor");
            Require(A::Attempt(x, scan, 31.8) && A::Reason(x) == "accepted" &&
                    A::WorkerVotes(x) == 2 && A::Released(x), "two fresh P0 votes must release the worker");
            Require(waitpid(child, nullptr, WNOHANG) < 0 && errno == ECHILD, "motion worker must be reaped");
        }
        {
            loc::LidarLoc x;
            prepare(x);
            auto child = A::Start(x, folder.string());
            Require(!A::Attempt(x, scan, 10) && A::Reason(x) == "awaiting_consistent_window",
                    "子进程必须完成首帧精配但不能直接提交");
            Require(!A::Attempt(x, scan, 10), "重复帧不可跨进程累计");
            Require(A::Attempt(x, scan, 10.1) && A::Released(x) && A::Reason(x) == "accepted",
                    "两次独立支持后主进程提交并释放子进程");
            Require(waitpid(child, nullptr, WNOHANG) < 0 && errno == ECHILD, "重定位子进程必须回收");
        }
        {
            loc::LidarLoc x;
            prepare(x);
            A::Start(x, folder.string());
            Require(!A::Attempt(x, scan, 20), "准备跨进程健康检查");
            x.ObserveLioHealth(false);
            Require(!A::Attempt(x, scan, 20.1) && A::Released(x), "健康状态失效后必须丢弃子进程窗口");
            x.ObserveLioHealth(true);
            A::Start(x, folder.string());
            Require(!A::Attempt(x, scan, 20.2), "重启后必须重新收集支持");
            x.RequestGlobalRelocalization();
            Require(A::Released(x), "外部重定位请求必须释放上个窗口");
        }
        {
            loc::LidarLoc x;
            prepare(x);
            A::Start(x, folder.string(), true);
            std::thread health([&] {
                for (int i = 0; i < 3000 && !std::filesystem::exists(folder / "probe.retrieving"); ++i)
                    usleep(1000);
                x.ObserveLioHealth(false);
                x.ObserveLioHealth(true);
                std::ofstream(folder / "probe.continue") << "ok";
            });
            const bool accepted = A::Attempt(x, scan, 25);
            health.join();
            Require(!accepted && A::Released(x) && A::Reason(x) == "stale_result",
                    "检索期间出现健康状态跳变，旧结果不得提交或累计");
        }
        {
            loc::RelocalizationChannel silent;
            Require(silent.Start({"/bin/sleep", "2"}), "启动超时测试");
            char data = 0;
            const auto start = std::chrono::steady_clock::now();
            Require(!silent.Receive(&data, 1, start + std::chrono::milliseconds(30)) &&
                    std::chrono::steady_clock::now() - start < std::chrono::seconds(1), "通道读取必须有界");
            loc::RelocalizationChannel crash;
            Require(crash.Start({"/bin/false"}), "启动提前退出测试");
            Require(!crash.Receive(&data, 1, start + std::chrono::seconds(1)), "提前退出不得产生有效响应");
            Require(!crash.Send(&data, 1, start + std::chrono::seconds(1)), "子进程退出后写入不得触发 SIGPIPE");
        }
        {
            loc::LidarLoc x;auto* b=prepare(x);
            Require(!A::Attempt(x,scan,100) && A::Count(x)==1,"首次新检索只能提供一次支持");
            Require(!A::Attempt(x,scan,100) && b->calls==1,"重复扫描不得再次检索或累计");
            Require(!A::Attempt(x,scan,99) && A::Count(x)==1,"时间倒退不得累计");
            b->throttled=true;
            Require(!A::Attempt(x,scan,100.1) && A::Count(x)==1,"节流期间保留窗口但不累计");
            b->throttled=false;b->offsets={1000};
            Require(!A::Attempt(x,scan,100.2) && A::Count(x)==1 && A::Reason(x)=="fresh_retrieval_support_missing",
                    "推进解即使通过几何检查也不能确认");
            b->offsets={0};
            Require(A::Attempt(x,scan,100.3) && b->calls==4,"新检索同簇支持才完成接受");
        }
        {
            loc::LidarLoc x;auto* b=prepare(x);
            Require(!A::Attempt(x,scan,200),"准备确认窗口");
            b->offsets={};Require(!A::Attempt(x,scan,201) && A::Count(x)==1,"检索无结果保留窗口");
            b->throttled=true;Require(!A::Attempt(x,scan,208.01) && A::Count(x)==0,"TTL按创建时刻到期");
            b->throttled=false;b->offsets={0};Require(!A::Attempt(x,scan,208.1) && A::Created(x)==208.1,"过期后重新计数");
            Require(A::Attempt(x,scan,208.2),"过期不会永久阻止恢复");
        }
        {
            loc::LidarLoc x;auto* b=prepare(x);b->offsets={0,20};
            Require(!A::Attempt(x,scan,300) && A::Count(x)==0 && A::Reason(x)=="ambiguous",
                    "两个不同空间解都成功时不能取第一个");
        }
        {
            loc::LidarLoc x;auto* b=prepare(x);
            b->offsets={0,.05,.1};
            Require(!A::Attempt(x,scan,300.1) && A::Count(x)==1,"同一落点的重复候选不是歧义");
            Require(A::Attempt(x,scan,300.2),"重复候选不阻止正常恢复");
        }
        {
            loc::LidarLoc x;auto* b=prepare(x);Require(!A::Attempt(x,scan,350),"准备截断测试");
            // 单独覆盖截断保护；即使关闭歧义否决，也不能把未精配强竞争解视为不存在。
            A::Ambiguity(x,false);A::Limit(x,1);b->offsets={0,20};
            Require(!A::Attempt(x,scan,350.1) && A::Reason(x)=="truncated_deferred" && A::Count(x)==1,
                    "被截断的新竞争簇不弱于胜出解时保留窗口且不累计");
            b->offsets={20};
            Require(!A::Attempt(x,scan,358.1) && A::Count(x)==1 && A::Created(x)==358.1,
                    "有效期结束后不再保留旧pending占位");
            Require(A::Attempt(x,scan,358.2),"新簇在过期后可重新确认");
        }
        {
            loc::LidarLoc x;auto* b=prepare(x);Require(!A::Attempt(x,scan,400),"准备健康测试");
            A::Health(x,400.01,false);A::Health(x,400.02,true);
            Require(!A::Attempt(x,scan,400.1) && A::Count(x)==1,"两次支持之间短暂不健康必须清零");
            x.ObserveLioHealth(false);  // 初始化/丢弃帧没有 NavState 输出。
            A::Health(x,400.03,true);
            Require(!A::Attempt(x,scan,400.15) && A::Count(x)==1,"无输出的不健康更新同样中断确认");
            x.SetInitialPose(SE3());Require(!A::Attempt(x,scan,400.2) && A::Count(x)==1,"外部设位姿清除旧支持");
            x.RequestGlobalRelocalization();Require(A::Count(x)==0,"静止冲突等重新请求不得沿用支持");
            // 多候选真实精配耗尽正预算，避免依赖“1 纳秒必能被时钟分辨”的假设。
            b->offsets={0,20};A::Budget(x,1.0);
            Require(!A::Attempt(x,scan,400.3) && A::Reason(x)=="budget_deferred" && A::Count(x)==0,
                    "预算不足不等于没有竞争候选");
            A::Budget(x,3000);b->offsets={0};
            Require(!A::Attempt(x,scan,400.4) && A::Count(x)==1,"准备预算暂缓前已有的确认");
            A::Budget(x,1.0);b->offsets={0,20};
            Require(!A::Attempt(x,scan,400.5) && A::Reason(x)=="budget_deferred" && A::Count(x)==1 && A::Created(x)==400.4,
                    "预算暂缓既不累计支持，也不清空或续期已有确认");
        }
        {
            loc::LidarLoc x;prepare(x);A::Budget(x,.000001);
            Require(!A::Attempt(x,scan,450),"单候选最多形成首次支持，不能直接接受");
            // 首个候选前也有预算检查。若时钟读数相同可完成该候选；否则应暂缓。
            // 不能把这种软预算的两种合法路径写成依赖平台计时分辨率的固定结论。
            Require((A::Count(x)==0 && A::Reason(x)=="budget_deferred") ||
                    (A::Count(x)==1 && A::Reason(x)=="awaiting_consistent_window"),
                    "单候选软预算允许入口暂缓或完成首次支持");
        }
        {
            loc::LidarLoc x;prepare(x);Require(!A::Attempt(x,scan,500),"准备全失败测试");
            CloudPtr absent(new PointCloudType(*scan));for(auto& p:*absent)p.z+=1000;
            Require(!A::Attempt(x,absent,500.1) && A::Count(x)==0,"选中候选全失败清除窗口");
        }
        {
            // A 在 x=20，B 在 x=0。单簇扫描在两处都成立。增加 x=-20 的同形点簇后，
            // A 将两簇投到地图的 x=20 和 x=0，B 有半数点落在图外。保留全部历史参与预检。
            CloudPtr only_a(new PointCloudType(*scan));
            for (auto p : *scan) {
                p.x -= 20.f;
                only_a->push_back(p);
            }
            const auto enter_ambiguity = [&](loc::LidarLoc& x, double t) {
                auto* b = prepare(x);
                b->offsets = {20.};
                Require(!A::Attempt(x, scan, t) && A::Count(x) == 1 && A::Created(x) == t,
                        "A 单独通过时仅有一次支持");
                b->offsets = {20., 0.};
                Require(!A::Attempt(x, scan, t + .1) && A::Reason(x) == "ambiguous" && A::Count(x) == 0,
                        "A 和 B 同时通过精配必须中断 A 的连续确认");
                b->offsets = {20.};
                return b;
            };
            const auto confirm_anew = [&](loc::LidarLoc& x, const CloudPtr& cloud, double first, double second) {
                Require(!A::Attempt(x, cloud, first) && A::Count(x) == 1 && A::Created(x) == first &&
                        A::Reason(x) == "awaiting_consistent_window",
                        "歧义解除后首次无竞争的新检索必须重新计数");
                Require(A::Attempt(x, cloud, second) && A::Reason(x) == "accepted",
                        "连续两次无竞争的新检索应完成确认");
            };
            {
                loc::LidarLoc x;
                auto* b = enter_ambiguity(x, 600.);
                Require(!A::Attempt(x, scan, 600.2) && A::Reason(x) == "ambiguous" && A::Count(x) == 0,
                        "检索只返回 A 时，历史 B 仍通过精配就必须继续否决");
                confirm_anew(x, only_a, 600.3, 600.4);
                Require(b->calls == 5, "每个不同时间戳都应触发新检索");
            }
            {
                loc::LidarLoc x;
                auto* b = enter_ambiguity(x, 650.);
                confirm_anew(x, only_a, 650.2, 650.3);
                Require(b->calls == 4, "歧义后的紧邻帧不能直接沿用歧义前的支持");
            }
            {
                loc::LidarLoc x;
                enter_ambiguity(x, 700.);
                x.ObserveLioHealth(false);
                A::Health(x, 700.15, true);
                // 仍是两处均可匹配的扫描，借此检查健康代变更后旧 B 是否真的失效。
                confirm_anew(x, scan, 700.2, 700.3);
            }
            {
                loc::LidarLoc x;
                enter_ambiguity(x, 800.);
                Require(!A::Attempt(x, scan, 807.9) && A::Reason(x) == "ambiguous" && A::Count(x) == 0,
                        "八秒有效期内仍需检查仅由历史推进的 B");
                // B 最后一次被新检索命中在 800.1，807.9 的历史推进不能让它无限续期。
                confirm_anew(x, scan, 808.2, 808.3);
            }
        }
        {
            loc::LidarLoc x;
            auto* b = prepare(x);
            A::Limit(x, 3);
            b->offsets = {0., 20., 40.};
            Require(!A::Attempt(x, scan, 900.) && A::Reason(x) == "ambiguous", "三簇竞争");
            b->offsets = {60.};
            Require(!A::Attempt(x, scan, 900.1) && A::Count(x) == 0, "第四个候选不能挤掉旧解");
            CloudPtr pair(new PointCloudType(*scan));
            for (auto p : *scan) { p.x -= 40.f; pair->push_back(p); }
            Require(!A::Attempt(x, pair, 900.2) && A::Reason(x) == "ambiguous" && A::Count(x) == 0,
                    "地图只支持 40 和 60 时，未重新检索到的 40 仍应参加复核");
            Require(!A::Attempt(x, pair, 900.3) && A::Count(x) == 0, "不得在竞争未决时发布");
        }
        std::filesystem::remove_all(folder);
        std::cout<<"重定位新检索、歧义、有效期与健康生命周期回归通过\n";
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<"；证据保留于 "<<folder<<'\n';return 1;}
}
