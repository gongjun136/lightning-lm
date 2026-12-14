#include "core/localization/lidar_loc/lidar_loc.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <pcl/io/pcd_io.h>
#include <unistd.h>
#include <sys/wait.h>
#include "utils/relocalization_channel.h"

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
    static int Serve(const std::string& path, bool probe) {
        LidarLoc worker;
        auto* backend = Prepare(worker, {}, path);
        if (probe) backend->health_probe = path + "/probe";
        worker.worker_mode_ = true;
        RelocalizationChannel channel(STDIN_FILENO);
        return worker.ServeRelocalization(channel) ? 0 : 1;
    }
    static pid_t Start(LidarLoc& loc, const std::string& path, bool probe = false) {
        loc.global_relocalizer_.reset();
        loc.remote_ready_ = true;
        loc.worker_ready_ = false;
        loc.worker_generation_ = loc.lio_health_generation_.load();
        loc.worker_started_ = std::chrono::steady_clock::now();
        loc.relocalization_channel_ = std::make_unique<RelocalizationChannel>();
        auto& channel = *loc.relocalization_channel_;
        if (!channel.Start({"/proc/self/exe", "--test-worker", path, probe ? "probe" : "normal"})) throw std::runtime_error("无法启动重定位测试");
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

static void Require(bool condition, const char* message) { if (!condition) throw std::runtime_error(message); }

int main(int argc, char** argv) {
    using namespace lightning;
    using A = loc::LidarLocRegressionAccess;
    if (argc == 4 && std::string(argv[1]) == "--test-worker")
        return A::Serve(argv[2], std::string(argv[3]) == "probe");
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
        std::filesystem::remove_all(folder);
        std::cout<<"重定位新检索、歧义、有效期与健康生命周期回归通过\n";
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<"；证据保留于 "<<folder<<'\n';return 1;}
}
