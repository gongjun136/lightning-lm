/**
 * @file lidar_loc.h
 * @brief 激光地图定位接口、配置与状态。
 * @see lightning::loc::LidarLoc
 */
#pragma once

#include <pcl/registration/icp.h>
#include <atomic>
#include <chrono>
#include <deque>
#include <future>
#include <fstream>
#include <iostream>
#include <pcl/kdtree/kdtree_flann.h>
#include <sensor_msgs/msg/point_cloud2.hpp>
#include <chrono>
#include <thread>

#include "common/nav_state.h"
#include "common/timed_pose.h"
#include "core/localization/global_relocalizer.h"
#include "core/localization/lidar_loc/implement_echo_filter.h"
#include "core/localization/lidar_loc/regional_geometry.h"
#include "core/localization/lidar_loc/motion_reachability.h"
#include "core/localization/lidar_loc/raw_motion_guard.h"
#include "core/localization/lidar_loc/recovery_odometry.h"
#include "core/localization/localization_result.h"
#include "core/localization/point_to_plane_registration.h"
#include "core/maps/tiled_map.h"
#include "utils/compute_budget.h"
#include "utils/compute_profiling.h"
#include "utils/match_failure_recorder.h"
#include "utils/tracking_overlap_policy.h"
#include "utils/tracking_gravity_policy.h"

#include "pclomp/ndt_omp_impl.hpp"

namespace lightning { class LaserMapping; }

namespace lightning::ui {
class PangolinWindow;
}

namespace lightning::loc {

class RelocalizationChannel;
namespace dtc { class RuntimeDtc; }

/**
 * @brief 管理激光点云的地图定位、跟踪与重定位。
 * @par 阅读顺序
 * 先看 Init()，再看 ProcessLO()、ProcessDR() 和 ProcessCloud() 的输入，
 * 最后通过 Align() 和 GetLocalizationResult() 了解处理与结果。
 * @note 主要点云处理须由调用方串行调用；成员锁不表示所有接口均线程安全。
 * @see @ref localization_module "定位模块"
 */
class LidarLoc {
   public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    /// 互斥锁的独占作用域锁。
    using UL = std::unique_lock<std::mutex>;

    /// 定位方法
    enum class LocMethod {
        NDT_OMP,  ///< OMP 版本 NDT。
    };

    /// 地图定位、跟踪及重定位参数；部分遗留选项当前不参与处理。
    struct Options {
        Options() {}

        bool display_realtime_cloud_ = false;          ///< 保留配置；本类实现未读取。
        bool debug_ = false;                           ///< 保留配置；本类实现未读取。
        LocMethod match_method_ = LocMethod::NDT_OMP;  ///< 保留配置；本类实现未读取。
        bool try_self_extrap_ = false;                 ///< 读取配置但对应的自身外推匹配分支当前停用。
        bool with_height_ = true;                      ///< 读取配置但对应的高度约束分支当前停用。
        bool force_2d_ = true;                         ///< 仅限制跟踪阶段 0.1 平滑后的位姿为二维；不约束首次定位或全局重定位。
        float min_init_confidence_ = 0.1;              ///< 初始化时要求的最小分值
        float min_tracking_confidence_ = 0.1;  ///< 正常跟踪接受匹配结果的最低置信度。
        bool regional_validation_ = false;
        bool motion_validation_ = false;
        bool reacquire_after_lio_reset_ = false;  ///< 积分断开后重新确认地图位姿。
        int relocalization_lost_frame_threshold_ = 5;  ///< 全局重定位后端就绪时，触发失锁重定位的连续匹配失败帧数。
        bool init_with_fp_ = true;                     ///< 是否使用功能点进行初始化
        bool enable_parking_static_ = false;           ///< 停车保持分支是否额外设置结果 valid_ 和 is_parking_；不控制是否跳过匹配。
        bool enable_icp_adjust_ = false;               ///< 是否使用icp调整ndt匹配结果提高定位精度

        // 点云过滤
        // float filter_z_min_ = -1.0;
        float filter_z_max_ = 30.0;  ///< 动态图层更新时点云 z 上限（m）；YAML 覆盖当前停用。
        // float filter_intensity_min_ = 10.0;
        // float filter_intensity_max_ = 100.0;

        // 地图配置
        std::shared_ptr<dtc::RuntimeDtc> runtime_dtc;  ///< 仅在线定位主进程注入。
        TiledMap::Options map_option_ = TiledMap::Options();  ///< 分块地图加载和动态图层配置。

        // 动态图层更新相关
        bool update_dynamic_cloud_ = true;     ///< 是否使用定位后的点云来更新动态图层
        double update_kf_dis_ = 5.0;           ///< 动态图层更新距离阈值（m）。
        double update_kf_time_ = 10.0;         ///< 动态图层更新时间阈值（s）。
        double update_lidar_loc_score_ = 2.2;  ///< 更新时激光定位匹配分值阈值
        double lidar_loc_odom_th_ = 0.3;       ///< 地图配准与 LO 水平平移增量差的拒绝阈值（m）。

        double max_update_cache_dis_ = 30.0;  ///< 遗留缓冲距离（m）；对应分支当前停用。
        std::string recover_pose_path_ = "./data/recover_pose.txt";  ///< 定位恢复位姿记录文件的路径。
        bool enable_relocalization_map_consistency_ = true;  ///< 是否对跟踪配准和重定位候选执行地图一致性验证。
        bool tracking_map_overlap_check_enabled_ = false;  ///< 仅控制正常跟踪的重合率拒绝；初始化/重定位始终保留原检查。
        double relocalization_bounds_margin_ = 0.5;  ///< 地图空间包围范围的外扩余量（m）。
        double relocalization_nearest_neighbor_distance_ = 0.5;  ///< 计算地图重合率使用的最大近邻距离（m）。
        double relocalization_min_inside_xy_ratio_ = 0.90;  ///< 接受候选所需的最小水平范围内点比例。
        double relocalization_min_overlap_ratio_ = 0.20;  ///< 接受候选所需的最小静态地图重合率。
        double relocalization_precheck_min_overlap_ratio_ = 0.20;  ///< 候选预检查的最小地图重合率。
        double tracking_map_max_gravity_angle_deg_ = diagnostics::kDefaultTrackingMaxGravityAngleDeg;
        double tracking_map_min_gravity_alignment_cos_ = diagnostics::DefaultTrackingMinGravityCos();
        double relocalization_min_gravity_alignment_cos_ = 0.95;  ///< 接受候选所需的最小重力方向一致性余弦。
        int relocalization_map_consistency_max_points_ = 50000;  ///< 精配后地图一致性检查的采样点数上限。
        int relocalization_precheck_max_points_ = 50000;  ///< 候选预检查的采样点数上限。
        int relocalization_validation_workers_ = 2;  ///< 候选验证使用的并行工作线程数。
        int relocalization_max_refinement_candidates_ = 3;  ///< 一次重定位精配候选数硬上限。
        double relocalization_refinement_time_budget_ms_ = 3000.0;  ///< 候选之间检查的精配软时间预算；单次求解仍受迭代上限约束。
        bool relocalization_reject_ambiguous_ = true;  ///< 不接受同时通过验证的多个空间解。
        double relocalization_candidate_separation_m_ = 2.0;  ///< 精配前后空间去重的平移界限。
        double relocalization_candidate_separation_deg_ = 10.0;  ///< 精配前后空间去重的转角界限。
        int relocalization_confirmation_count_ = 2;  ///< 接受候选所需的连续确认次数。
        double relocalization_confirmation_max_translation_ = 1.0;  ///< 连续确认之间允许的最大平移差（m）。
        double relocalization_confirmation_max_rotation_deg_ = 5.0;  ///< 连续确认之间允许的最大旋转差（deg）。
        double relocalization_confirmation_max_interval_ = 8.0;  ///< 待确认候选从创建扫描起的有效期（s），中间等待不续期。
        std::string relocalization_refinement_backend_ = "ndt";  ///< 候选精配后端名称。
        PointToPlaneRegistration::Options relocalization_plane_icp_options_;  ///< 点面 ICP 候选精配参数。
        std::string relocalization_debug_dir_;  ///< 候选验证的调试产物输出目录。
    };

    /// 最近匹配和重定位的诊断快照；比例仅在对应检查执行后有意义。
    struct MatchMetrics {
        double confidence = 0.0;  ///< 最近精配分数：NDT 变换分数或平面 ICP 的 1/(1+RMSE)，不是统一标定的概率。
        int iterations = 0;  ///< 本次匹配使用的迭代次数。
        int active_map_chunks = 0;  ///< 本次匹配加载的地图块数量。
        bool relocalization_attempted = false;  ///< 本帧是否尝试全局重定位。
        bool relocalization_candidate_found = false;  ///< 本次重定位是否检索到候选。
        bool relocalization_accepted = false;  ///< 本次重定位是否接受候选。
        int relocalization_candidate_id = -1;  ///< 本次重定位候选的数据库 ID。
        double relocalization_score = 0.0;  ///< 本次重定位候选检索分值。
        int relocalization_candidate_count = 0;  ///< 本次检索返回的候选数量。
        int relocalization_candidates_prechecked = 0;  ///< 本次预检查阶段的候选总数，含关闭检查时直接放行的候选。
        int relocalization_confirmation_count = 0;  ///< 当前候选连续确认的次数。
        int relocalization_query_submap_size = 0;  ///< 本次查询使用的子地图帧数。
        double relocalization_search_time_ms = 0.0;  ///< 本次候选检索耗时（ms）。
        bool map_consistency_evaluated = false;  ///< 是否进入地图一致性检查；缺少前置数据时也为真，需结合点数和通过标志。
        bool map_consistency_passed = false;  ///< 是否通过地图一致性验证。
        std::size_t map_consistency_points = 0;  ///< 地图一致性验证使用的点数。
        double map_inside_xy_ratio = 0.0;  ///< 候选点落在地图水平边界内的比例。
        double map_inside_xyz_ratio = 0.0;  ///< 候选点落在地图三维边界内的比例。
        double map_overlap_ratio = 0.0;  ///< 候选点与静态地图近邻重合的比例。
        double map_min_gravity_alignment_cos = diagnostics::UnknownMinGravityCos();  ///< 本次地图检查实际阈值，未检查时未知。
        double map_gravity_alignment_cos = 0.0;  ///< 候选重力方向与地图竖直方向的一致性余弦。
    };

    struct MatchStats : MatchMetrics {
        bool ndt_metrics_available = false, ndt_converged = false;
        bool ndt_numerical_failure = false;
        bool ndt_transform_finite = false, ndt_confidence_finite = false;
        int ndt_max_iterations = 0;
        double ndt_epsilon = 0, min_confidence = 0;
        bool NdtBudgetExhausted() const {
            return ndt_metrics_available && !ndt_numerical_failure && !ndt_converged &&
                ndt_max_iterations > 0 && iterations >= ndt_max_iterations;
        }
        bool success = false;  ///< 最近局部配准及后续门控结果；并非每次 ProcessCloud() 都刷新。
        bool registration_pose_available = false;  ///< 本次精配确实产生了有限位姿，不能将初值伪装成匹配结果。
        const char* registration_reason = "not_attempted";  ///< NDT 基础配准判定说明，指向静态字符串；后续门控拒绝时也可能仍为 accepted。
        std::string relocalization_reason;  ///< 本次重定位的接受或拒绝原因。
        const char* map_rejection_reason = "not_evaluated";
    };

    /// 构造匹配器并保存初始选项；地图和线程由 Init() 准备。
    explicit LidarLoc(Options options = Options());
    // 仅供本程序的重定位子进程入口使用，不启动 ROS 或在线输出。
    static int RunRelocalizationWorker(const std::string& config, const std::string& map);
    /// 停止取证写入并等待仍可连接的地图线程，不执行 Finish() 的地图持久化。
    virtual ~LidarLoc();

    /**
     * @brief 读取地图定位配置，准备地图与重定位后端，最后启动地图更新线程。
     * @param config_path YAML 配置文件路径。
     * @return 必需配置或地图准备失败返回 false；后端不可用是否致命取决于地图归一化要求。
     * @note YAML 和外参读取异常可能向调用方传播。
     * @par 主要流程
     * 以下阶段与函数体中的“阶段 N”使用相同名称，按实际执行顺序阅读；早退分支不会经过后续阶段。
     * 1. <b>读取预算并检查地图元数据</b>：读取 YAML，验证计算预算；启用地图高度归一化时要求地图元数据可读。
     * 2. <b>读取跟踪与重定位门控</b>：设置地图加载范围、匹配阈值与确认条件；后端专属配置可覆盖共用重定位参数。
     * 3. <b>读取候选细化参数</b>：装配平面 ICP 参数及后端专属覆盖；此处读取配置，不执行配准。
     * 4. <b>校验参数并补齐定位选项</b>：验证细化和地图一致性参数，再读取功能点、静止处理、ICP 微调等定位开关。
     * 5. <b>加载地图并准备匹配目标</b>：设置动态图层策略，加载地图索引与可选验证缓存；有功能点时加载首个功能点附近的地图。
     * 6. <b>初始化全局重定位后端</b>：按配置创建 BTC 或 SOLiD；后端初始化失败时，归一化地图要求返回 false，否则保留 NDT 定位能力。
     * 7. <b>加入恢复位姿并启动地图线程</b>：存在恢复文件时将其读作功能点，可选初始化取证写入器后再启动地图更新线程；恢复位姿尚未通过本帧匹配验证，取证初始化异常被捕获后继续运行。
     */
    bool Init(const std::string& config_path);

    /**
     * @brief 缓存按时间非递减到达的 LO 状态并更新 LO 可靠性。
     * @param state LO 状态，时间戳为传感器时间（s）；允许与队尾时间相等。
     * @return 时间戳早于队尾时返回 false，否则缓存并返回 true；不检查 pose_is_ok_。
     */
    bool ProcessLO(const NavState& state);
    /// 前端初始化或丢弃帧没有输出 NavState 时，也必须撤销旧确认的健康连续性。
    void ObserveLioHealth(bool healthy) {
        lio_confirmation_healthy_.store(healthy);
        if (!healthy) lio_health_generation_.fetch_add(1);
    }

    /**
     * @brief 对定位点云做基础检查，运行初始化或跟踪并记录本帧耗时。
     * @param cloud_input 非空、已去畸变的主雷达系点云；header.stamp 为扫描起点（ns）。共享所有权被保存在 current_scan_，调用方应避免并发修改。
     * @return 点数不足返回 false，且不重置上一帧匹配统计；返回 true 仅表示已调用 Align()，定位有效性应另查结果状态。
     * @par 主要流程
     * 以下阶段与函数体中的“阶段 N”使用相同名称，按实际执行顺序阅读；早退分支不会经过后续阶段。
     * 1. <b>检查定位点云</b>：断言指针非空，并拒绝少于 50 个点的输入。
     * 2. <b>准备帧统计并运行匹配</b>：重置帧统计、保存输入点云，交给 Align() 处理初始化、静止或跟踪分支。
     * 3. <b>记录耗时并结束处理</b>：启用统计时记录匹配结果及各步骤耗时；函数随后返回 true，不以此替代定位有效标志。
     */
    bool ProcessCloud(CloudPtr cloud_input, const ImplementEchoFrame& echo_frame = {},
                      std::size_t degraded_ndt_limit = 0);
    /// 仅由匹配线程在 ProcessCloud 返回后读取。未进行常规跟踪时为 0。
    double TrackingMatchSeconds() const { return frame_profiling_.tracking_match_sec; }
    /// 在生产线程绑定同一帧的 LO、外参与健康代次，匹配线程只读该快照。
    ImplementEchoFrame CaptureImplementFrame(const LaserMapping& lio, const NavState& state);
    bool ImplementAnglesEnabled() const { return implement_filter_.UsesSw956e(); }
    bool MotionValidationEnabled() const { return options_.motion_validation_; }
    MotionReachability& MotionHistory() { return motion_history_; }
    void SetMotionLever(const Vec3d& body) {
        motion_body_ = body;
        motion_body_valid_ = body.allFinite();
    }
    ImplementInputBuffer& ImplementInputsBuffer() { return implement_inputs_; }

    /**
     * @brief 校验并缓存 DR 状态；帧处理时再按时间关联。
     * @param state DR 状态，时间戳为传感器时间（s）；允许与队尾时间相等。
     * @return pose_is_ok_ 为 false 或时间戳早于队尾时返回 false，否则缓存并返回 true。
     * @see AssignDRPose()
     */
    bool ProcessDR(const NavState& state);

    /**
     * @brief 返回当前保存的地图位姿、传感器时间（s）和分数，以及最新 LO 队尾的速度（若有）。
     * @note 速度原样复制自队尾，既非扫描时刻插值，也未转换到地图系；此接口不做雷达与 IMU 外参转换，字段不保证同一时刻或坐标系。
     * @note 此结果本身不能判断定位是否有效；请检查 GetLocalizationResult()。
     */
    NavState GetState();

    /// @brief 清零分数、清除激光定位有效标志并设为 INITIALIZING；不清除位姿。
    void SetInitRltState();

    /**
     * @brief 从另一初值配准，并仅在分数显著优于当前结果时采用。
     * @param input 输入点云。
     * @param pose 输入候选初值；接受时写回配准位姿。
     * @return 采用候选时返回 true，否则返回 false。
     */
    bool TryOtherSolution(CloudPtr input, SE3& pose);

    /**
     * @brief 从给定位姿执行局部配准及可选地图一致性检查，成功时提交定位状态。
     * @param input 非空且包含点的点云；调用前须准备对应地图匹配目标。
     * @param fp_pose 地图系初始位姿。
     * @return 配准和启用的一致性检查均通过时返回 true。
     * @note 成功时按点云 header 时刻写入结果时间，与 Align() 估计的扫描结束时刻不同。
     * @see Localize(), Align()
     */
    bool InitWithFP(CloudPtr input, const SE3& fp_pose);

    /**
     * @brief 根据已加载地图重建 NDT 及可选 ICP 匹配目标。
     * @return 使用点面 ICP 后端时，其目标准备失败返回 false；其他情况返回 true。
     * @note 调用前须已创建地图；后台更新线程也会调用此函数。
     */
    bool UpdateGlobalMap();

    /// @brief 定位是否已经成功初始化
    bool LocInited();

    /// @brief 仅替换上一地图位姿；不清空动态图层或重置初始化状态。
    void ResetLastPose(const SE3& last_pose);

    /**
     * @brief 以地图系预测位姿启动局部配准，并检查收敛、数值和分数。
     * @par 主要流程
     * 以下阶段与函数体中的“阶段 N”使用相同名称，按实际执行顺序阅读；早退分支不会经过后续阶段。
     * 1. <b>准备目标与初值</b>：保存输入初值并清空匹配统计；目标地图不可用时直接返回 false。
     * 2. <b>执行 NDT 并检查基础结果</b>：持有匹配锁，选择分辨率和点数预算；用收敛、有限数值与分数阈值判定基础成功。
     * 3. <b>执行可选 ICP 微调</b>：只在已初始化且 NDT 成功时执行；ICP 收敛且平移、转角修正分别不超过 0.05 m、0.05 rad 才采用。
     * 4. <b>写回候选位姿与统计</b>：数值有效时写回候选位姿并记录结果；返回 false 不保证 pose 保持原值，也不表示已通过 Align() 的全部门控。
     * @param pose 输入地图系初值；输出配准后的位姿，返回 false 时也可能被修改。
     * @param confidence NDT 执行后写入分数；目标不可用时保持原值。
     * @param input 输入点云
     * @param output 配准输出点云；NDT 或 ICP 可写入，即使最终返回 false。
     * @param use_rough_res 是否使用粗分辨率
     * @return 局部配准通过基础检查返回 true；Align() 仍须检查里程计增量和可选地图一致性。
     * @see @ref loc_read_acceptance "局部配准通过后还要验证什么"
     */
    bool Localize(SE3& pose, double& confidence, CloudPtr input, CloudPtr output, bool use_rough_res = false,
                  const CloudPtr& tracking_source = nullptr, std::size_t degraded_ndt_limit = 0,
                  dtc::RuntimeDtc* match_dtc = nullptr);

    /// 设置可选显示窗口。
    void SetUI(std::shared_ptr<ui::PangolinWindow> ui) { ui_ = ui; }

    /// @brief 保存地图系初值并取消已初始化状态，后续点云尝试从该初值定位。
    void SetInitialPose(SE3 init_pose);

    /// 清除当前地图定位状态并请求重新全局定位；外部健康监测也可触发。
    void RequestGlobalRelocalization();

    /**
     * @brief 在结果锁保护下复制缓存结果快照。
     * @note lidar_loc_valid_ 表示缓存的匹配有效性；判断当前匹配和新鲜度需结合
     * lidar_match_stamp_。valid_ 也不表示每帧都发生真实匹配。
     */
    LocalizationResult GetLocalizationResult() {
        UL lock(result_mutex_);
        return localization_result_;
    }

    /// @brief 复制最近匹配统计，并刷新当前活动地图块数；调用方须避免与帧处理并发。
    MatchStats GetLastMatchStats() const;

    /// @brief 停止并等待地图线程，满足持久化配置时保存动态图层；应在 Init() 成功且停止输入后调用一次。
    void Finish();

    /// 返回当前 LO 可靠性标志。
    bool LidarLocThinkLOReliable() { return lo_reliable_; }

   private:
    friend struct LidarLocRegressionAccess;
    // 内部函数
    /**
     * @brief 按初始化或跟踪状态处理点云，决定是否接受地图位姿或退回 LO 外推。
     * @par 主要流程
     * 以下阶段与函数体中的“阶段 N”使用相同名称，按实际执行顺序阅读；早退分支不会经过后续阶段。
     * 1. <b>对齐帧时间与里程计</b>：以扫描起点加全局扫描周期估计结束时刻，分别为本帧关联 LO 和 DR 位姿。
     * 2. <b>处理静止保持</b>：已初始化且 parking_ 为真时跳过匹配并沿用上一地图位姿；可选设置结果的 valid_ 和 is_parking_，随后返回。
     * 3. <b>执行首次定位或重定位</b>：未初始化时尝试外部初值、可选功能点和全局候选；DR 可控制功能点失败重试，该分支结束本帧。
     * 4. <b>构造跟踪初值</b>：将 LO 相对运动接到上次地图位姿上；自身外推只用于后续平滑性比较。
     * 5. <b>配准并限制单帧修正</b>：加载附近地图并调用 Localize()，保留原始解，再将修正缩放为 0.1 并应用可选二维限制。
     * 6. <b>验证匹配并决定恢复</b>：先用原始配准解检查 LO 增量，再做可选地图一致性验证；失败退回 LO 初值，连续失败可触发重定位。
     * 7. <b>更新位姿与定位状态</b>：成对更新地图位姿与里程计时刻，写入 GOOD、FOLLOWING_DR 或 INITIALIZING 及相关状态。
     * 8. <b>更新动态图层与恢复记录</b>：按成功、距离或时间、分数条件更新动态图层，维护历史，并在文件可打开时保存恢复位姿。
     * @param input 已通过 ProcessCloud() 基础检查的定位点云。
     * @see @ref loc_read_prior "地图匹配初值", @ref loc_read_recovery "拒绝匹配后的状态"
     */
    void Align(const CloudPtr& input, const ImplementEchoFrame& echo_frame, std::size_t degraded_ndt_limit);

    /**
     * @brief 按帧时间插值或受限外推 LO 位姿，并用匹配量测更新速度。
     * @note 速度取 PoseInterp 返回的 best_match，不作速度插值；同时转换一份到 LO 本体坐标系。
     * @param timestamp 点云结束时刻（s）。
     * @return 插值成功返回 true；失败时清除当前 LO 位姿有效标志。
     */
    bool AssignLOPose(double timestamp);

    /**
     * @brief 按帧时间插值或受限外推 DR 位姿，并从匹配状态设置静止标志。
     * @param timestamp 点云结束时刻（s）。
     * @return 插值成功返回 true；失败时清除 DR 位姿有效标志和静止标志。
     */
    bool AssignDRPose(double timestamp);

    /**
     * @brief 遗留静止节流逻辑：根据 parking_ 计数周期性返回 false；当前无调用者。
     * @param timestamp 保留参数，当前未使用。
     * @return parking_ 为真且计数未达到阈值时返回 true，否则返回 false。
     */
    bool CheckStatic(double timestamp);

    /**
     * @brief 将当前时间记为上次定位时间。
     * @param input 保留参数，当前未使用。
     */
    void UpdateState(const CloudPtr& input);

    /**
     * @brief 后台更新地图匹配目标。
     */
    void UpdateMapThread();

    /**
     * @brief 围绕输入偏航角粗搜索，选择最高分并在超过初始化阈值时精配。
     * @param pose 输入地图系初值，输出最高分候选或精配位姿。
     * @param confidence 输出最终分数。
     * @param input 输入点云。
     * @param output 配准输出点云。
     * @return 最终分数严格大于初始化阈值时返回 true；当前初始化流程未调用此函数。
     */
    bool YawSearch(SE3& pose, double& confidence, CloudPtr input, CloudPtr output);

    /**
     * @brief 比较候选地图位姿和 LO 的水平平移增量，超阈值时更新 LO 可靠性。
     * @param current_pose_esti 当前帧地图系候选位姿。
     * @param delta_posi 输出水平平移增量差的范数（m）。
     * @return 有上一帧 LO 且差值超阈值时返回 false，否则返回 true。
     */
    bool CheckLidarOdomValid(const SE3& current_pose_esti, double& delta_posi);
    /**
     * @brief 细化全局候选并做跨帧确认，通过后提交地图位姿和 GOOD 状态。
     * @details 候选循环内执行阶段 4–6；未通过细化或地图检查时继续下一候选。
     * @return 仅最终接受返回 true；无候选、验证失败或仍待确认均返回 false。
     * @par 主要流程
     * 以下阶段与函数体中的“阶段 N”使用相同名称，按实际执行顺序阅读；早退分支不会经过后续阶段。
     * 1. <b>取得待确认或新检索候选</b>：要求后端就绪且有当前 LO；后续帧优先沿用待确认的 map→odom 关系，否则向后端累积并检索。
     * 2. <b>检查检索结果并建立统计</b>：无返回结果时已结束；有结果后记录检索状态，未被后端接受或候选为空时返回 false。
     * 3. <b>预检地图并限制细化数量</b>：启用检查时并行预检并等待完成；筛选后在细化上限为正时按重叠率和检索分数排序裁剪。
     * 4. <b>逐个细化并验证地图</b>：为候选加载目标，执行 NDT 或平面 ICP，再验证地图一致性；失败继续下一候选。
     * 5. <b>累计跨帧一致确认</b>：比较 map→odom 关系，更新连续确认计数；确认不足时保存候选并返回 false。
     * 6. <b>提交接受的地图位姿</b>：确认达标后写入位姿、GOOD 状态与配对里程计，清空待确认状态并返回 true；PGO 重置由上层处理。
     * 7. <b>记录候选全部失败</b>：仅候选列表耗尽时到达；记录失败，必要时丢弃复用的待确认候选。
     * @see @ref loc_read_confirmation "全局候选的连续确认"
     */
    bool TryGlobalRelocalization(const CloudPtr& input);
    bool RunIsolatedAttempt(const CloudPtr& input, std::uint64_t generation);
    bool RelocalizationReady() const;
    bool CommitRelocalization(const SE3& refined_pose, double refinement_score,
                              MatchStats summary, double confirmation_interval);
    bool ServeRelocalization(RelocalizationChannel& channel);
    /// 仅新扫描的新检索支持可增加确认；推进候选和不健康区间不计数。
    bool ConfirmRelocalization(const SE3& refined_pose, bool fresh_retrieval);
    /// 在匹配线程消费健康/外部重置、过期请求，不跨线程修改候选集合。
    void RefreshRelocalizationConfirmation();
    /**
     * @brief 从当前帧统计和阈值构造失败取证记录，尚不保存点云。
     * @param input 当前非空点云，用于计算采样步长。
     * @param stats 匹配及地图一致性统计。
     * @param stage 失败阶段。
     * @param detail 拒绝原因；空指针记为 unknown。
     * @param maximum_points 一致性检查的采样点数上限。
     * @param minimum_overlap 本次检查的最小重合率。
     * @return 包含传感器时间、阶段、阈值和统计的记录。
     */
    diagnostics::MatchFailureRecorder::Frame MakeFailureEvidence(
        const CloudPtr& input, const MatchStats& stats,
        diagnostics::MatchFailureRecorder::Stage stage, const char* detail,
        std::size_t maximum_points, double minimum_overlap) const;
    /**
     * @brief 将失败帧及点云交给取证记录器；未配置记录器或已初始化的非跟踪事件会跳过。
     * @param input 当前点云。
     * @param frame 已填充的失败记录。
     * @return true 表示已入队，不表示后台写入已完成。
     */
    bool RecordFailureEvidence(const CloudPtr& input,
                               const diagnostics::MatchFailureRecorder::Frame& frame);
    /// 一次地图一致性检查的结果；points 为零时比例没有测量意义。
    struct MapConsistencyResult {
        bool evaluated = false;  ///< 是否进入一致性检查；前置数据不足而提前返回时也为真。
        bool passed = false;  ///< 候选是否通过地图一致性检查。
        const char* reason = "map_evidence_unavailable";
        std::size_t points = 0;  ///< 一致性检查实际使用的点数。
        double inside_xy_ratio = 0.0;  ///< 落在地图水平包围范围内的点比例。
        double inside_xyz_ratio = 0.0;  ///< 落在地图三维包围范围内的点比例。
        double overlap_ratio = 0.0;  ///< 在配置距离内找到静态地图近邻的点比例。
        double map_min_gravity_alignment_cos = diagnostics::UnknownMinGravityCos();  ///< 按本次阶段选取的实际阈值。
        double gravity_alignment_cos = 0.0;  ///< 候选重力方向与地图竖直方向的一致性余弦。
    };
    /// @brief 加载 global.pcd 并建立边界及各验证线程的近邻索引；地图不可用返回 false。
    bool BuildRelocalizationMapCache();
    /**
     * @brief 检查候选的地图边界、静态地图重合率和重力方向。
     * @param input 待检查扫描；空指针或空点云不通过。
     * @param pose 扫描到地图系的候选变换。
     * @param worker_index 使用的近邻索引编号；并行调用需使用各自索引。
     * @param min_overlap_ratio 本次接受所需的最小重合率。
     * @param maximum_points 采样点数上限，至少按 1 计算步长。
     * @param phase 明确指定跟踪、初始化或重定位；重力阈值独立于重合率开关。
     * @return 检查结果；缺少当前 LO 或地图索引时 evaluated 为真但不通过。
     */
    MapConsistencyResult EvaluateRelocalizationMapConsistency(
        const CloudPtr& input, const SE3& pose, std::size_t worker_index,
        double min_overlap_ratio, std::size_t maximum_points, diagnostics::OverlapGate overlap_gate,
        diagnostics::MatchPhase phase, RegionalGeometry* geometry = nullptr) const;
    /// 将一致性检查结果复制到最近匹配统计。
    void ApplyMapConsistencyResult(const MapConsistencyResult& result);
    /**
     * @brief 执行并记录一致性检查；配置禁用时直接返回 true。
     * @param input 待验证扫描。
     * @param pose 扫描到地图系的候选变换。
     * @return 禁用检查或检查通过时为 true。
     */
    bool ValidateRelocalizationMapConsistency(const CloudPtr& input, const SE3& pose, RegionalGeometry* geometry = nullptr);
    /**
     * @brief 将地图系扫描保存为 PCD，并生成带一致性统计的俯视图。
     * @param static_map 地图系静态地图点云。
     * @param scan_world 已转换到地图系的扫描点云。
     * @param map_min 地图包围盒下界（m）。
     * @param map_max 地图包围盒上界（m）。
     * @param stats 图中标注的一致性统计。
     * @note 调试目录为空或点云指针为空时跳过；文件异常只记录告警。
     */
    void SaveRelocalizationBirdseye(const CloudPtr& static_map, const CloudPtr& scan_world,
                                    const Vec3d& map_min, const Vec3d& map_max,
                                    const MatchStats& stats);

    /// 单帧计时与 NDT 工作量；计时以 ms 记录单调时钟经过时间、线程和进程 CPU 时间，valid 区分未测量和零耗时。
    struct FrameProfiling {
        profiling::TimingSample assign_pose;  ///< 本帧分派 LIO/DR 位姿的耗时。
        profiling::TimingSample map_load;  ///< 本帧加载活动地图的耗时。
        profiling::TimingSample implement_filter;  ///< 机构姿态解算与四帧筛选的耗时。
        profiling::TimingSample ndt_align;  ///< 本帧 NDT 匹配的耗时。
        profiling::TimingSample icp_adjust;  ///< 本帧 ICP 调整的耗时。
        profiling::TimingSample state_update;  ///< 本帧更新定位状态的耗时。
        profiling::TimingSample dynamic_map;  ///< 本帧更新动态图层的耗时。
        profiling::TimingSample recover_pose_io;  ///< 本帧记录恢复位姿的 I/O 耗时。
        profiling::TimingSample relocalization_poll;  ///< 本帧检查重定位任务结果的耗时。
        double tracking_match_sec = 0.0;  ///< 当前局部跟踪匹配耗时，不含初始化和重定位。
        std::size_t ndt_point_limit = 0;  ///< 本帧 NDT 实际使用的点数上限，0 表示不限。
        bool ndt_retry = false;  ///< 上一轮局部跟踪被拒后重试。
        int ndt_calls = 0;  ///< 本帧调用 NDT 的次数。
        std::size_t ndt_input_points = 0;  ///< 本帧最近一次 NDT 调用的输入点数，多次调用时不累计。
    } frame_profiling_;  ///< 合格点云帧开始时重置的计时和工作量统计。

    // 成员变量
    Options options_;  ///< 跟踪、地图更新与重定位配置。
    compute::ComputeBudget compute_budget_;  ///< NDT 线程数、正常跟踪及失败重试预算。

    std::mutex match_mutex_;  ///< 保护匹配器替换及 Localize() 中的配准操作。

    /// NDT 点云配准器类型。
    using NDTType = pclomp::NormalDistributionsTransform<PointType, PointType>;
    NDTType::Ptr pcl_ndt_ = nullptr;  ///< 正常跟踪使用的 NDT 匹配器。
    NDTType::Ptr pcl_ndt_rough_ = nullptr;  ///< 粗分辨率

    /// ICP 点云配准器类型。
    using ICPType = pcl::IterativeClosestPoint<PointType, PointType>;
    ICPType::Ptr pcl_icp_ = nullptr;  ///< 可选的匹配结果 ICP 调整器。

    ImplementInputBuffer implement_inputs_;
    ImplementEchoFilter implement_filter_;
    std::uint64_t implement_observations_ = 0;
    CloudPtr current_scan_ = nullptr;                   ///< 当前输入扫描的共享指针，未复制点云。
    std::shared_ptr<ui::PangolinWindow> ui_ = nullptr;  ///< 可选的定位点云与匹配状态显示窗口。
    SE3 last_loc_pose_;  ///< 遗留成员，当前实现未读写。

    std::mutex initial_pose_mutex_;  ///< 保护初始位姿设置和相关重定位请求操作。
    bool initial_pose_set_ = false;  ///< 定位是否被手动设置
    SE3 initial_pose_;               ///< 手动设置的初始位姿
    bool PrepareRelocalizationTarget(const SE3& pose);
    MotionReachability motion_history_;
    Vec3d motion_body_ = Vec3d::Zero();  // Set before subscriptions start.
    bool motion_body_valid_ = false;
    ReachabilityEvidence motion_evidence_;
    bool loc_inited_ = false;        ///< 定位是否初始化成功
    bool evidence_ever_localized_ = false;  ///< 区分首次启动与运行中的全局重定位取证。

    // 地图匹配线程独占。匹配慢、排队丢帧或单次不健康不改变此计数。
    std::uint64_t seen_integration_reset_ = 0;
    bool ConsumeIntegrationReset(const ImplementEchoFrame& frame);
    double current_timestamp_ = 0;  ///< 当前扫描的传感器时间（s）。
    std::int64_t current_match_started_steady_ns_ = 0;  ///< 本次 ProcessCloud 开始的 steady_clock 时间（ns），接受匹配后才对外提交。
    double last_timestamp_ = 0;     ///< 上次更新状态的传感器时间（s）。

    RecoveryStream recovery_stream_;  ///< 只在前端取帧线程更新。
    RecoveryOdometry recovery_odometry_;
    RecoveryEvidence recovery_evidence_;
    RawMotionGuard raw_motion_guard_;  ///< 仅保留通过全部检查的原始地图匹配与同期 LO 的关系。
    bool last_lo_pose_set_ = false;  ///< 是否已有上一帧 LIO 相对位姿。
    bool current_lo_pose_set_ = false;  ///< 当前帧是否找到对应 LIO 位姿。
    SE3 last_lo_pose_;     ///< 上一定位帧关联的 LO 位姿。
    SE3 current_lo_pose_;  ///< 当前帧关联的 LO 位姿。

    bool last_dr_pose_set_ = false;  ///< 是否已有上一帧 DR 相对位姿。
    bool current_dr_pose_set_ = false;  ///< 当前帧是否找到对应 DR 位姿。
    SE3 last_dr_pose_;     ///< 上一定位帧关联的 DR 位姿。
    SE3 current_dr_pose_;  ///< 当前帧关联的 DR 位姿。
    bool parking_ = false;  ///< 按当前帧匹配到的 DR 状态设置的静止标志。

    double try_other_guess_trans_th_ = 0.3;               ///< 保留的初值平移差阈值（m）；对应分支当前停用。
    double try_other_guess_rot_th_ = 0.5 * M_PI / 180.0;  ///< 保留的初值旋转差阈值（rad）；对应分支当前停用。
    // double low_vel_th_ = 1.0;                             // 低速阈值m/s
    // double update_cache_dis_ = 0;                         // 动态图层的更新缓冲距离

    std::deque<double> ave_scores_;  ///< 近期匹配的分值情况

    Vec3d current_vel_b_ = Vec3d::Zero();  ///< 当前帧关联的 LO 速度，转换至 LO 本体（IMU）坐标系（m/s）。
    Vec3d current_vel_ = Vec3d::Zero();    ///< 当前帧关联的 LO 世界/里程计系速度（m/s）。

    std::deque<TimedPose> lidar_loc_pose_queue_;  ///< 地图定位位姿历史

    std::atomic<bool> lo_reliable_{true};  ///< 当前 LIO 相对运动是否可信。
    int lo_reliable_cnt_ = 0;  ///< LIO 可靠性判定的累计计数。

    SE3 last_abs_pose_;            ///< 上一次绝对定位，绝对定位来自于地图匹配得到的位姿
    TimedPose last_dyn_upd_pose_;  ///< 上次更新动态图层时使用的位姿
    SE3 current_abs_pose_;         ///< 本次的绝对定位
    bool last_abs_pose_set_ = false;  ///< 是否已有上一帧地图绝对位姿。
    double current_score_ = 1e5;  ///< 最近地图匹配的原始分值。
    MatchStats last_match_stats_;  ///< 最近一帧地图匹配与重定位的诊断汇总。
    int match_fail_count_ = 0;  ///< 连续地图匹配失败的次数。
    int static_count_ = 0;  ///< 静止判定的累计次数。

    int rtk_reset_cnt_ = 0;  ///< 遗留 RTK 重置计数，当前实现未读写。

    std::mutex result_mutex_;  ///< 保护部分定位结果的读写；并非所有字段写入都持有此锁。
    LocalizationResult localization_result_;  ///< 输出结果

    // 相对运动观测队列
    std::mutex lo_pose_mutex_;  ///< 保护 LIO 状态历史队列。
    std::deque<NavState> lo_pose_queue_;  ///< 按时间保存的 LIO 状态，用于匹配扫描；实际最多 49 条。

    std::mutex dr_pose_mutex_;  ///< 保护 DR 状态历史队列。
    std::deque<NavState> dr_pose_queue_;  ///< 按时间保存的 DR 状态，用于帧时间关联及功能点初始化重试；实际最多 999 条。

    std::vector<SE3> fp_init_fail_pose_vec_;  ///< 功能点初值及失败时 DR 位置的记录，用于限制重试。
    double fp_last_tried_time_ = 0;  ///< 功能点重试门控时间；InitWithFP 失败写 header.stamp × 1e-6，Align 失败写 current_time（s），部分成功路径清零。

    bool update_map_quit_ = false;  ///< 请求地图更新线程退出的标志；不提供通用线程同步保证。
    std::thread update_map_thread_;            ///< 地图更新
    std::shared_ptr<TiledMap> map_ = nullptr;  ///< 按位姿加载活动块并管理动态层的分块地图。
    std::unique_ptr<RelocalizationChannel> relocalization_channel_;
    std::uint64_t worker_generation_ = 0, request_sequence_ = 0;
    std::string worker_config_;
    std::chrono::steady_clock::time_point worker_started_{}, retry_after_{};
    bool worker_ready_ = false;
    bool remote_ready_ = false, worker_mode_ = false, worker_has_evidence_ = false;
    diagnostics::MatchFailureRecorder::Frame worker_evidence_;
    double worker_interval_ = 0.0;
    std::unique_ptr<GlobalRelocalizer> global_relocalizer_;  ///< 当前选择的全局候选检索后端。
    std::string relocalization_backend_name_ = "btc";  ///< 全局检索后端名称，如 BTC 或 SOLiD。
    std::shared_ptr<PointToPlaneRegistration> relocalization_plane_registration_;  ///< 重定位候选的点面精配验证器。
    CloudPtr relocalization_static_map_;  ///< 重定位一致性验证使用的静态地图点云。
    std::atomic<bool> overlap_reset_requested_{false};  ///< 外部重置请求在匹配线程消费，避免并发修改观察器。
    diagnostics::TrackingOverlapObserver overlap_observer_;  ///< 只记录已接受的低重合率帧。
    std::unique_ptr<diagnostics::MatchFailureRecorder> overlap_observation_recorder_;  ///< 独立观察目录、配额和计数。
    std::unique_ptr<diagnostics::MatchFailureRecorder> match_failure_recorder_;  ///< 有界保存被拒绝的原始匹配证据。
    Vec3d relocalization_map_min_ = Vec3d::Zero();  ///< 静态地图空间包围盒下界（m）。
    Vec3d relocalization_map_max_ = Vec3d::Zero();  ///< 静态地图空间包围盒上界（m）。
    std::vector<std::unique_ptr<pcl::KdTreeFLANN<PointType>>> relocalization_kdtrees_;  ///< 按验证工作线程保存的静态地图最近邻索引。
    /// 跨帧确认中的全局候选及其 map→odom 关系。
    struct PendingRelocalization {
        bool valid = false;  ///< 当前待确认的重定位候选是否有效。
        SE3 T_map_odom;  ///< 候选对应的里程计坐标系到地图坐标系变换。
        SE3 pose;  ///< 候选精配后的地图定位位姿。
        int candidate_id = -1;  ///< 待确认候选的数据库 ID。
        int query_submap_size = 0;  ///< 待确认候选使用的查询子地图帧数。
        double score = 0.0;  ///< 待确认候选的检索分值。
        double ndt_confidence = 0.0;  ///< 待确认候选精配分数；平面 ICP 后端使用 1/(1+RMSE)。
        double timestamp = 0.0;  ///< 当前候选对应的传感器时间戳（s）。
        double created_timestamp = 0.0;  ///< 本次同簇确认窗口起点，不因等待而顺延。
        std::uint64_t health_generation = 0;  ///< 创建时的前端健康代际。
        int confirmation_count = 0;  ///< 当前候选已通过的连续确认次数。
    } pending_relocalization_;  ///< 当前等待跨帧确认的重定位候选。
    struct CachedRelocalizationHypothesis {
        SE3 T_map_odom;
        double timestamp = 0.0;  ///< 最近一次新检索的传感器时间，纯里程计推进不得续期。
        std::uint64_t health_generation = 0;
    };
    // 每个不同空间解独立推进。与能累计接受票的唯一候选分开管理。
    std::vector<CachedRelocalizationHypothesis> relocalization_hypotheses_;
    std::atomic<std::uint64_t> lio_health_generation_{0};  ///< 任一次真实不健康更新都使旧支持失效。
    std::atomic<bool> lio_confirmation_healthy_{true};
    std::atomic<bool> confirmation_reset_requested_{false};
    double last_relocalization_attempt_timestamp_ = -std::numeric_limits<double>::infinity();
    bool relocalization_event_active_ = false;  ///< 是否已发出本轮重定位开始事件。
    double map_height_ = 0;  ///< 初始化位姿高度（m）；对应高度约束分支当前停用。
    int relocalization_debug_index_ = 0;  ///< 重定位调试产物的编号。

    bool has_set_pose_ = false;  ///< 退出保存的抑制标志；当前仅默认初始化，SetInitialPose() 修改的是 initial_pose_set_。

    std::ofstream recover_pose_out_;  ///< 记录定位恢复位姿的输出文件流。
};

}  // namespace lightning::loc
